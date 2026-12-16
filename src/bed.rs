//! BED input: the negative space (sorted, non-overlapping), the excludelist, the repeat-class strata
//! (4th column, overlaps resolved by the first interval in the file) and the target regions.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

use anyhow::{bail, Context, Result};

#[derive(Clone, Debug)]
pub struct Interval {
    pub start: u64,
    pub end: u64,
    /// Index of the 4th-column name in the class list (strata only; 0 otherwise).
    pub class: u8,
    /// Line order in the file, for "first match wins".
    pub order: usize,
}

/// Intervals of one BED, per contig (indexed by BAM tid), in file order.
pub struct Bed {
    pub per_tid: Vec<Vec<Interval>>,
    /// Class names in order of first appearance, after "none" (strata only).
    pub classes: Vec<String>,
}

/// Reads a BED. `contigs` maps contig names to (tid, length) from the BAM header.
pub fn read_bed(
    path: &str,
    contigs: &HashMap<String, (usize, u64)>,
    n_tids: usize,
    name_column: bool,
    check_merged: bool,
) -> Result<Bed> {
    let reader = BufReader::new(File::open(path).with_context(|| format!("cannot open {path}"))?);
    let mut per_tid: Vec<Vec<Interval>> = vec![Vec::new(); n_tids];
    let mut classes = vec!["none".to_string()];
    for (n, line) in reader.lines().enumerate() {
        let line = line?;
        let n = n + 1;
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 || (name_column && f.len() < 4) {
            bail!(
                "{path}:{n}: expected {} or more tab-separated columns",
                if name_column { 4 } else { 3 }
            );
        }
        let Some(&(tid, length)) = contigs.get(f[0]) else {
            bail!("{path}:{n}: contig '{}' is not in the BAM header", f[0]);
        };
        let start: u64 = f[1]
            .parse()
            .with_context(|| format!("{path}:{n}: bad start"))?;
        let end: u64 = f[2]
            .parse()
            .with_context(|| format!("{path}:{n}: bad end"))?;
        if end > length || start >= end {
            bail!(
                "{path}:{n}: interval {}:{start}-{end} is empty or outside the contig",
                f[0]
            );
        }
        let mut class = 0;
        if name_column {
            let name = f[3];
            class = match classes.iter().position(|c| c == name) {
                Some(i) => i,
                None => {
                    classes.push(name.to_string());
                    classes.len() - 1
                }
            };
            if classes.len() > 255 {
                bail!("the strata BED has more than 254 classes");
            }
        }
        per_tid[tid].push(Interval {
            start,
            end,
            class: class as u8,
            order: n,
        });
    }
    if check_merged {
        for ivs in &per_tid {
            for w in ivs.windows(2) {
                if w[1].start < w[0].start {
                    bail!(
                        "{path}: not sorted (line {} starts before line {}); sort it with sort -k1,1 -k2,2n",
                        w[1].order,
                        w[0].order
                    );
                }
                if w[1].start < w[0].end {
                    bail!(
                        "{path}: overlapping intervals at line {}; merge it with bedtools merge",
                        w[1].order
                    );
                }
            }
        }
    }
    Ok(Bed { per_tid, classes })
}

/// Intervals of one contig sorted by start, with the running maximum of the ends, for finding the
/// intervals that overlap a range without an interval tree.
pub struct IntervalIndex {
    ivs: Vec<Interval>,
    max_end: Vec<u64>,
}

impl IntervalIndex {
    pub fn new(mut ivs: Vec<Interval>) -> Self {
        ivs.sort_by_key(|iv| (iv.start, iv.order));
        let mut max_end = Vec::with_capacity(ivs.len());
        let mut m = 0;
        for iv in &ivs {
            m = m.max(iv.end);
            max_end.push(m);
        }
        IntervalIndex { ivs, max_end }
    }

    /// The intervals overlapping [start, end), in file order.
    pub fn overlapping(&self, start: u64, end: u64) -> Vec<&Interval> {
        let first = self.max_end.partition_point(|&m| m <= start);
        let mut out: Vec<&Interval> = self.ivs[first..]
            .iter()
            .take_while(|iv| iv.start < end)
            .filter(|iv| iv.end > start)
            .collect();
        out.sort_by_key(|iv| iv.order);
        out
    }
}

/// Number of positions of `a` that are not in `b` (both per contig; `b` may overlap itself).
pub fn count_outside(a: &[Interval], b: &[Interval]) -> u64 {
    let mut merged: Vec<(u64, u64)> = b.iter().map(|iv| (iv.start, iv.end)).collect();
    merged.sort();
    let mut m: Vec<(u64, u64)> = Vec::new();
    for (s, e) in merged {
        match m.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => m.push((s, e)),
        }
    }
    let mut outside = 0;
    for iv in a {
        let mut covered = 0;
        let first = m.partition_point(|&(_, e)| e <= iv.start);
        for &(s, e) in m[first..].iter().take_while(|&&(s, _)| s < iv.end) {
            covered += e.min(iv.end) - s.max(iv.start);
        }
        outside += iv.end - iv.start - covered;
    }
    outside
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iv(start: u64, end: u64, order: usize) -> Interval {
        Interval {
            start,
            end,
            class: 0,
            order,
        }
    }

    #[test]
    fn overlapping_in_file_order() {
        let idx = IntervalIndex::new(vec![iv(50, 60, 1), iv(0, 100, 2), iv(200, 300, 3)]);
        let o: Vec<usize> = idx.overlapping(55, 58).iter().map(|i| i.order).collect();
        assert_eq!(o, vec![1, 2]);
        assert!(idx.overlapping(100, 200).is_empty());
        assert_eq!(idx.overlapping(150, 201).len(), 1);
    }

    #[test]
    fn outside() {
        let a = vec![iv(0, 100, 1), iv(200, 300, 2)];
        let b = vec![iv(50, 250, 1), iv(60, 70, 2)];
        assert_eq!(count_outside(&a, &b), 50 + 50);
        assert_eq!(count_outside(&a, &[]), 200);
    }
}
