//! One shard of the negative space: a run of whole 1 kb blocks on one contig. The shard reads the
//! BAM once over its tile, counts every base it owns into the thread's count table, then removes the
//! bases of the germline positions it found by re-reading only the reads over those positions. Its
//! per-position depth gives the depth histogram and, when asked for, the per-position depth rows.

use std::collections::{BTreeMap, HashMap};

use anyhow::{bail, Result};
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{self, Read, Record};
use rust_htslib::faidx;

use crate::bed::{Interval, IntervalIndex};
use crate::bins::{
    self, base_index, cell_index, fnv1a64, AGREEMENT, BASES, CYCLE, DEPTH, FAMILY, FRAG_UNKNOWN,
};

pub const BLOCK_SIZE: u64 = 1000;
const FLAG_FILTER: u16 = 0x4 | 0x100 | 0x200 | 0x400; // unmapped, secondary, QC fail, duplicate
const PER_BASE_TAGS: [&[u8; 2]; 8] = [b"ad", b"bd", b"ae", b"be", b"ac", b"bc", b"aq", b"bq"];
const GERMLINE_REGION_GAP: u64 = 1000;

pub struct Config {
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub expect_min_baseq: u8,
    pub germline_vaf: f64,
    pub germline_min_alt: u32,
    pub spot_check_every: u64,
    /// Keep one depth row per counted position (the per-position depth file)
    pub write_depth: bool,
    pub classes: Vec<String>,
    pub dims: [usize; 8],
}

/// A shard as planned: positions [i0, i1) of the contig's negative space (whole blocks from b0), the
/// intervals they fall in, and the tile of the contig whose reads it checks once.
pub struct Shard {
    pub tid: u32,
    pub contig: String,
    pub contig_len: u64,
    pub i0: u64,
    pub i1: u64,
    pub b0: u64,
    /// (start, end, local index of start)
    pub ivs: Vec<(u64, u64, u64)>,
    pub tile_start: u64,
    pub tile_end: u64,
}

impl Shard {
    fn n_pos(&self) -> usize {
        (self.i1 - self.i0) as usize
    }

    fn pos_of(&self, local: u64) -> u64 {
        let k = self.ivs.partition_point(|iv| iv.2 <= local) - 1;
        self.ivs[k].0 + (local - self.ivs[k].2)
    }
}

#[derive(Default, Clone)]
pub struct Qc {
    pub covered_bp: u64,
    pub germline_positions: u64,
    pub germline_excluded_bases: u64,
    pub excludelist_bases: u64,
    pub overlap_bases: u64,
    pub n_bases: u64,
    pub low_quality_bases: u64,
    pub insertions: u64,
    pub deletions: u64,
    pub reads_checked: u64,
    pub spot_check_positions: u64,
    pub spot_check_disagreements: u64,
}

impl Qc {
    pub fn add(&mut self, o: &Qc) {
        self.covered_bp += o.covered_bp;
        self.germline_positions += o.germline_positions;
        self.germline_excluded_bases += o.germline_excluded_bases;
        self.excludelist_bases += o.excludelist_bases;
        self.overlap_bases += o.overlap_bases;
        self.n_bases += o.n_bases;
        self.low_quality_bases += o.low_quality_bases;
        self.insertions += o.insertions;
        self.deletions += o.deletions;
        self.reads_checked += o.reads_checked;
        self.spot_check_positions += o.spot_check_positions;
        self.spot_check_disagreements += o.spot_check_disagreements;
    }
}

/// A counted position of the per-position depth file: tid, position, trinucleotide context, depth.
pub type DepthRow = (u32, u64, [u8; 3], u32);

/// What one worker thread accumulates over its shards. Rows carry their sort keys so the merged
/// output does not depend on which thread ran which shard.
pub struct Acc {
    pub bases: Vec<u64>,
    pub mismatches: HashMap<usize, [u64; 4]>,
    pub events: Vec<(u32, u64, String)>,
    pub sites: Vec<(u32, u64, String)>,
    pub blocks: Vec<(u32, u64, String)>,
    /// Positions per (reference-strand context, depth), depth 0 included
    pub depth_hist: BTreeMap<([u8; 3], u32), u64>,
    /// Depth of every counted position with depth 1 or more (only with Config::write_depth)
    pub depth_rows: Vec<DepthRow>,
    pub qc: Qc,
}

impl Acc {
    pub fn new(n_cells: usize) -> Self {
        Acc {
            bases: vec![0; n_cells],
            mismatches: HashMap::new(),
            events: Vec::new(),
            sites: Vec::new(),
            blocks: Vec::new(),
            depth_hist: BTreeMap::new(),
            depth_rows: Vec::new(),
            qc: Qc::default(),
        }
    }
}

/// A negative-space interval of the shard with its reference bases, padded by one base on each side
/// where the contig allows, for the trinucleotide context.
struct LoadedIv {
    start: u64,
    end: u64,
    local0: u64,
    ref_start: u64,
    seq: Vec<u8>,
}

impl LoadedIv {
    /// The reference-strand trinucleotide centred on p, with N beyond the ends of the contig.
    fn context(&self, p: u64, contig_len: u64) -> [u8; 3] {
        [
            if p == 0 {
                b'N'
            } else {
                self.seq[(p - 1 - self.ref_start) as usize]
            },
            self.seq[(p - self.ref_start) as usize],
            if p + 1 >= contig_len {
                b'N'
            } else {
                self.seq[(p + 1 - self.ref_start) as usize]
            },
        ]
    }
}

/// Per-read values that every base of the read needs.
struct ReadInfo {
    cycle_from_left: bool,
    lead_h: u32,
    trail_h: u32,
    n: u32,
    frag: Option<(u64, u64)>,
    mate_span: Option<(u64, u64)>,
    family_bin: usize,
    family: i64,
    hash: u64,
    strand: u8,
    read_label: &'static str,
    mapq: u8,
}

enum Mode<'a> {
    /// Count every base and write events; check the reads of the tile.
    Count,
    /// Take out the bases of the flagged positions in [start, end) again.
    Subtract {
        germline: &'a [bool],
        start: u64,
        end: u64,
    },
}

struct Buffers {
    seq: Vec<u8>,
    ac: Vec<u8>,
    bc: Vec<u8>,
    ad: Vec<u32>,
    bd: Vec<u32>,
}

pub struct Worker<'a> {
    pub cfg: &'a Config,
    pub bam: bam::IndexedReader,
    pub fasta: faidx::Reader,
    pub acc: Acc,
    buf: Buffers,
}

struct ShardState<'s> {
    shard: &'s Shard,
    ivs: Vec<LoadedIv>,
    excluded: Vec<bool>,
    class: Vec<u8>,
    depth: Vec<[u32; 4]>,
    block_bases: Vec<u64>,
    block_mismatches: Vec<u64>,
    /// (local index, pos, line) of the shard's events, before the germline positions are dropped
    events: Vec<(u64, u64, String)>,
}

impl<'a> Worker<'a> {
    pub fn new(cfg: &'a Config, bam_path: &str, fasta_path: &str) -> Result<Self> {
        Ok(Worker {
            cfg,
            bam: bam::IndexedReader::from_path(bam_path)?,
            fasta: faidx::Reader::from_path(fasta_path)?,
            acc: Acc::new(cfg.dims.iter().product()),
            buf: Buffers {
                seq: Vec::new(),
                ac: Vec::new(),
                bc: Vec::new(),
                ad: Vec::new(),
                bd: Vec::new(),
            },
        })
    }

    pub fn run(
        &mut self,
        shard: &Shard,
        excl: Option<&IntervalIndex>,
        strata: Option<&IntervalIndex>,
    ) -> Result<()> {
        let mut st = self.load(shard, excl, strata)?;
        let mut rec = Record::new();

        // one pass over the tile (plus one base, for a leading insertion anchored on its last base)
        self.bam.fetch((
            shard.tid as i32,
            shard.tile_start as i64,
            shard.tile_end as i64 + 1,
        ))?;
        while let Some(r) = self.bam.read(&mut rec) {
            r?;
            self.read_record(&rec, &mut st, &Mode::Count)?;
        }

        // germline flags and site rows from the depth of every base counted above
        let n = shard.n_pos();
        let mut germline = vec![false; n];
        let mut flagged: Vec<u64> = Vec::new();
        #[allow(clippy::needless_range_loop)] // local indexes several per-position arrays
        for local in 0..n {
            let d = st.depth[local];
            let total: u32 = d.iter().sum();
            if total == 0 {
                continue;
            }
            self.acc.qc.covered_bp += 1;
            let pos = shard.pos_of(local as u64);
            let refb = st.ref_at(pos);
            let ri = base_index(refb).expect("counted bases have an A/C/G/T reference base");
            let max_alt = (0..4).filter(|&i| i != ri).map(|i| d[i]).max().unwrap();
            if max_alt == 0 {
                continue;
            }
            let is_germline = max_alt >= self.cfg.germline_min_alt
                && (max_alt as f64) > self.cfg.germline_vaf * total as f64;
            if is_germline {
                germline[local] = true;
                flagged.push(pos);
                self.acc.qc.germline_positions += 1;
                self.acc.qc.germline_excluded_bases += total as u64;
            }
            self.acc.sites.push((
                shard.tid,
                pos,
                format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    shard.contig,
                    pos + 1,
                    refb as char,
                    total,
                    d[0],
                    d[1],
                    d[2],
                    d[3],
                    bins::fraction6(max_alt as u64, total as u64),
                    is_germline as u8
                ),
            ));
        }

        // take the germline positions out of the count table and the blocks again: re-read the
        // reads over them, in regions of nearby positions
        let mut i = 0;
        while i < flagged.len() {
            let mut j = i;
            while j + 1 < flagged.len() && flagged[j + 1] - flagged[j] <= GERMLINE_REGION_GAP {
                j += 1;
            }
            let (start, end) = (flagged[i], flagged[j] + 1);
            self.bam
                .fetch((shard.tid as i32, start as i64, end as i64))?;
            while let Some(r) = self.bam.read(&mut rec) {
                r?;
                self.read_record(
                    &rec,
                    &mut st,
                    &Mode::Subtract {
                        germline: &germline,
                        start,
                        end,
                    },
                )?;
            }
            i = j + 1;
        }

        for (local, pos, line) in st.events.drain(..) {
            if !germline[local as usize] {
                self.acc.events.push((shard.tid, pos, line));
            }
        }

        // depth of every position the count table covers (A/C/G/T reference, not excluded, not
        // germline): the depth histogram, and the per-position rows when asked for
        for iv in &st.ivs {
            for p in iv.start..iv.end {
                let local = (iv.local0 + p - iv.start) as usize;
                if st.excluded[local]
                    || germline[local]
                    || base_index(iv.seq[(p - iv.ref_start) as usize]).is_none()
                {
                    continue;
                }
                let depth: u32 = st.depth[local].iter().sum();
                let ctx = iv.context(p, shard.contig_len);
                *self.acc.depth_hist.entry((ctx, depth)).or_insert(0) += 1;
                if self.cfg.write_depth && depth > 0 {
                    self.acc.depth_rows.push((shard.tid, p, ctx, depth));
                }
            }
        }
        for (k, (bases, mm)) in st.block_bases.iter().zip(&st.block_mismatches).enumerate() {
            let first = k as u64 * BLOCK_SIZE;
            let last = ((k as u64 + 1) * BLOCK_SIZE).min(n as u64) - 1;
            self.acc.blocks.push((
                shard.tid,
                shard.b0 + k as u64,
                format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    shard.contig,
                    shard.b0 + k as u64,
                    shard.pos_of(first),
                    shard.pos_of(last) + 1,
                    last - first + 1,
                    bases,
                    mm
                ),
            ));
        }
        Ok(())
    }

    /// The shard's reference bases and per-position annotations.
    fn load<'s>(
        &mut self,
        shard: &'s Shard,
        excl: Option<&IntervalIndex>,
        strata: Option<&IntervalIndex>,
    ) -> Result<ShardState<'s>> {
        let mut ivs = Vec::with_capacity(shard.ivs.len());
        for &(start, end, local0) in &shard.ivs {
            let ref_start = start.saturating_sub(1);
            let ref_end = (end + 1).min(shard.contig_len); // exclusive
            let seq =
                self.fasta
                    .fetch_seq(&shard.contig, ref_start as usize, ref_end as usize - 1)?;
            if seq.len() as u64 != ref_end - ref_start {
                bail!(
                    "the reference has no sequence for {}:{}-{}",
                    shard.contig,
                    ref_start,
                    ref_end
                );
            }
            let seq = seq.to_ascii_uppercase();
            ivs.push(LoadedIv {
                start,
                end,
                local0,
                ref_start,
                seq,
            });
        }
        let n = shard.n_pos();
        let span = (shard.ivs[0].0, shard.ivs.last().unwrap().1);
        let mut excluded = vec![false; n];
        let mut class = vec![0u8; n];
        let paint = |others: &[&Interval], f: &mut dyn FnMut(usize, &Interval)| {
            for o in others {
                for iv in &ivs {
                    let (s, e) = (o.start.max(iv.start), o.end.min(iv.end));
                    for p in s..e.max(s) {
                        f((iv.local0 + p - iv.start) as usize, o);
                    }
                }
            }
        };
        if let Some(x) = excl {
            paint(&x.overlapping(span.0, span.1), &mut |i, _| {
                excluded[i] = true
            });
        }
        if let Some(x) = strata {
            // file order, and a position keeps the first class it gets
            paint(&x.overlapping(span.0, span.1), &mut |i, o| {
                if class[i] == 0 {
                    class[i] = o.class
                }
            });
        }
        let n_blocks = (n as u64).div_ceil(BLOCK_SIZE) as usize;
        Ok(ShardState {
            shard,
            ivs,
            excluded,
            class,
            depth: vec![[0; 4]; n],
            block_bases: vec![0; n_blocks],
            block_mismatches: vec![0; n_blocks],
            events: Vec::new(),
        })
    }

    fn read_record(&mut self, rec: &Record, st: &mut ShardState, mode: &Mode) -> Result<()> {
        let cfg = self.cfg;
        let flags = rec.flags();
        if flags & FLAG_FILTER != 0 || rec.mapq() < cfg.min_mapq {
            return Ok(());
        }
        let counting = matches!(mode, Mode::Count);
        let shard = st.shard;
        let pos = rec.pos() as u64;
        let owned = counting && pos >= shard.tile_start && pos < shard.tile_end;
        let n = rec.seq_len();

        for tag in PER_BASE_TAGS {
            if let Ok(a) = rec.aux(tag) {
                let len = aux_len(&a);
                if len != n {
                    bail!(
                        "read {}: tag {} has {} values but SEQ has {} bases; the per-base tags must be clipped with \
                        SEQ (fgbio ClipBam --auto-clip-attributes)",
                        String::from_utf8_lossy(rec.qname()),
                        String::from_utf8_lossy(tag),
                        len,
                        n
                    );
                }
            }
        }
        let family = match rec.aux(b"cD").ok().and_then(|a| aux_int(&a)) {
            Some(v) => v,
            None => bail!(
                "read {} has no cD tag; the input must be an fgbio duplex consensus BAM",
                String::from_utf8_lossy(rec.qname())
            ),
        };

        let b = &mut self.buf;
        b.seq.clear();
        b.seq.extend(rec.seq().as_bytes());
        fill_string(rec.aux(b"ac").ok(), n, &mut b.ac);
        fill_string(rec.aux(b"bc").ok(), n, &mut b.bc);
        fill_depth(rec.aux(b"ad").ok(), n, &mut b.ad);
        fill_depth(rec.aux(b"bd").ok(), n, &mut b.bd);
        let hash = fnv1a64(rec.qname());

        if owned {
            self.acc.qc.reads_checked += 1;
            if cfg.spot_check_every > 0 && hash.is_multiple_of(cfg.spot_check_every) {
                for i in 0..n {
                    let (a, c, s) = (b.ac[i], b.bc[i], b.seq[i]);
                    if a == c && a != b'N' && s != b'N' {
                        self.acc.qc.spot_check_positions += 1;
                        if s != a {
                            self.acc.qc.spot_check_disagreements += 1;
                        }
                    }
                }
            }
        }

        let cigar = rec.raw_cigar();
        let op = |c: u32| c & 0xf;
        let len = |c: u32| (c >> 4) as u64;
        let lead_h = cigar
            .first()
            .filter(|&&c| op(c) == 5)
            .map_or(0, |&c| len(c) as u32);
        let trail_h = cigar
            .last()
            .filter(|&&c| op(c) == 5)
            .map_or(0, |&c| len(c) as u32);
        let paired = flags & 0x1 != 0;
        let same_contig_mate = paired && flags & 0x8 == 0 && rec.mtid() == rec.tid();
        let frag = (same_contig_mate && rec.insert_size() != 0).then(|| {
            let fs = pos.min(rec.mpos() as u64);
            (fs, fs + rec.insert_size().unsigned_abs())
        });
        let mate_span = if same_contig_mate && flags & 0x80 != 0 {
            match rec.aux(b"MC") {
                Ok(Aux::String(mc)) => {
                    let ms = rec.mpos() as u64;
                    Some((ms, ms + cigar_ref_len(mc)?))
                }
                _ => None,
            }
        } else {
            None
        };
        let info = ReadInfo {
            cycle_from_left: flags & 0x10 == 0,
            lead_h,
            trail_h,
            n: n as u32,
            frag,
            mate_span,
            family_bin: FAMILY.index(family.clamp(0, u32::MAX as i64) as u32),
            family,
            hash,
            strand: if flags & 0x10 != 0 { b'-' } else { b'+' },
            read_label: if flags & 0x40 != 0 {
                "R1"
            } else if flags & 0x80 != 0 {
                "R2"
            } else {
                "SE"
            },
            mapq: rec.mapq(),
        };

        // walk the CIGAR: indel events (counting pass) and the aligned blocks
        let (mut q, mut r) = (0u64, pos);
        for &c in cigar {
            let (o, l) = (op(c), len(c));
            match o {
                0 | 7 | 8 => {
                    self.aligned_block(st, &info, q, r, l, mode, rec);
                    q += l;
                    r += l;
                }
                1 | 2 => {
                    if counting && r > 0 {
                        if let Some(local) = st.local_of(r - 1) {
                            if !st.excluded[local] {
                                if o == 1 {
                                    self.acc.qc.insertions += 1;
                                } else {
                                    self.acc.qc.deletions += 1;
                                }
                            }
                        }
                    }
                    if o == 1 {
                        q += l;
                    } else {
                        r += l;
                    }
                }
                3 => r += l,
                4 => q += l,
                _ => {}
            }
        }
        Ok(())
    }

    /// The bases of one aligned CIGAR block [r, r + l) that fall in the shard's negative space.
    #[allow(clippy::too_many_arguments)]
    fn aligned_block(
        &mut self,
        st: &mut ShardState,
        info: &ReadInfo,
        q: u64,
        r: u64,
        l: u64,
        mode: &Mode,
        rec: &Record,
    ) {
        let cfg = self.cfg;
        let rend = r + l;
        let first = st.ivs.partition_point(|iv| iv.end <= r);
        let quals = rec.qual();
        for k in first..st.ivs.len() {
            let iv = &st.ivs[k];
            if iv.start >= rend {
                break;
            }
            let (s, e) = (iv.start.max(r), iv.end.min(rend));
            for p in s..e {
                let local = (iv.local0 + p - iv.start) as usize;
                let refb = iv.seq[(p - iv.ref_start) as usize];
                let Some(ri) = base_index(refb) else { continue };
                let counting = match mode {
                    Mode::Count => true,
                    Mode::Subtract {
                        germline,
                        start,
                        end,
                    } => {
                        if !germline[local] || p < *start || p >= *end {
                            continue;
                        }
                        false
                    }
                };
                if let Some((ms, me)) = info.mate_span {
                    if p >= ms && p < me {
                        if counting {
                            self.acc.qc.overlap_bases += 1;
                        }
                        continue;
                    }
                }
                let qi = (q + p - r) as usize;
                let base = self.buf.seq[qi];
                let Some(bi) = base_index(base) else {
                    if counting {
                        self.acc.qc.n_bases += 1;
                    }
                    continue;
                };
                let qual = quals[qi];
                if qual < cfg.min_baseq {
                    continue;
                }
                if st.excluded[local] {
                    if counting {
                        self.acc.qc.excludelist_bases += 1;
                    }
                    continue;
                }

                let cycle = if info.cycle_from_left {
                    info.lead_h + qi as u32
                } else {
                    info.trail_h + info.n - 1 - qi as u32
                };
                let fdist = info.frag.map(|(fs, fe)| {
                    let d = (p as i64 - fs as i64).min(fe as i64 - 1 - p as i64);
                    d.max(0) as u32
                });
                let (ad, bd) = (self.buf.ad[qi], self.buf.bd[qi]);
                let (ac, bc) = (self.buf.ac[qi], self.buf.bc[qi]);
                let agree = 2 - (ac == base) as usize - (bc == base) as usize;
                let cls = st.class[local] as usize;
                let cell = cell_index(
                    &cfg.dims,
                    [
                        ri,
                        CYCLE.index(cycle),
                        fdist.map_or(FRAG_UNKNOWN, |d| CYCLE.index(d)),
                        info.family_bin,
                        DEPTH.index(ad.min(bd)),
                        DEPTH.index(ad.max(bd)),
                        agree,
                        cls,
                    ],
                );
                let block = local / BLOCK_SIZE as usize;
                let mismatch = bi != ri;

                if !counting {
                    self.acc.bases[cell] -= 1;
                    st.block_bases[block] -= 1;
                    if mismatch {
                        self.acc.mismatches.get_mut(&cell).unwrap()[bi] -= 1;
                        st.block_mismatches[block] -= 1;
                    }
                    continue;
                }

                if qual < cfg.expect_min_baseq {
                    self.acc.qc.low_quality_bases += 1;
                }
                st.depth[local][bi] += 1;
                self.acc.bases[cell] += 1;
                st.block_bases[block] += 1;
                if mismatch {
                    self.acc.mismatches.entry(cell).or_insert([0; 4])[bi] += 1;
                    st.block_mismatches[block] += 1;
                    let ctx = iv.context(p, st.shard.contig_len);
                    let line = format!(
                        "{}\t{}\t{}\t{}\t{}\t{:016x}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        st.shard.contig,
                        p + 1,
                        refb as char,
                        base as char,
                        String::from_utf8_lossy(&ctx),
                        info.hash,
                        info.strand as char,
                        info.read_label,
                        cycle,
                        fdist.map_or("NA".to_string(), |d| d.to_string()),
                        info.family,
                        ad,
                        bd,
                        ac as char,
                        bc as char,
                        cfg.classes[cls],
                        info.mapq
                    );
                    st.events.push((local as u64, p, line));
                }
            }
        }
    }
}

impl ShardState<'_> {
    fn local_of(&self, p: u64) -> Option<usize> {
        let k = self.ivs.partition_point(|iv| iv.end <= p);
        let iv = self.ivs.get(k)?;
        (p >= iv.start).then(|| (iv.local0 + p - iv.start) as usize)
    }

    fn ref_at(&self, p: u64) -> u8 {
        let k = self.ivs.partition_point(|iv| iv.end <= p);
        let iv = &self.ivs[k];
        iv.seq[(p - iv.ref_start) as usize]
    }
}

fn aux_len(a: &Aux) -> usize {
    match a {
        Aux::String(s) => s.len(),
        Aux::ArrayI8(x) => x.len(),
        Aux::ArrayU8(x) => x.len(),
        Aux::ArrayI16(x) => x.len(),
        Aux::ArrayU16(x) => x.len(),
        Aux::ArrayI32(x) => x.len(),
        Aux::ArrayU32(x) => x.len(),
        Aux::ArrayFloat(x) => x.len(),
        _ => 1,
    }
}

fn aux_int(a: &Aux) -> Option<i64> {
    Some(match *a {
        Aux::I8(v) => v as i64,
        Aux::U8(v) => v as i64,
        Aux::I16(v) => v as i64,
        Aux::U16(v) => v as i64,
        Aux::I32(v) => v as i64,
        Aux::U32(v) => v as i64,
        _ => return None,
    })
}

/// A per-base string tag (ac, bc), or all N when the read has none (a single-strand consensus).
fn fill_string(a: Option<Aux>, n: usize, buf: &mut Vec<u8>) {
    buf.clear();
    match a {
        Some(Aux::String(s)) => buf.extend_from_slice(s.as_bytes()),
        _ => buf.resize(n, b'N'),
    }
}

/// A per-base depth array (ad, bd), or all 0 when the read has none.
fn fill_depth(a: Option<Aux>, n: usize, buf: &mut Vec<u32>) {
    buf.clear();
    match a {
        Some(Aux::ArrayU8(x)) => buf.extend(x.iter().map(|v| v as u32)),
        Some(Aux::ArrayI8(x)) => buf.extend(x.iter().map(|v| v.max(0) as u32)),
        Some(Aux::ArrayU16(x)) => buf.extend(x.iter().map(|v| v as u32)),
        Some(Aux::ArrayI16(x)) => buf.extend(x.iter().map(|v| v.max(0) as u32)),
        Some(Aux::ArrayU32(x)) => buf.extend(x.iter()),
        Some(Aux::ArrayI32(x)) => buf.extend(x.iter().map(|v| v.max(0) as u32)),
        _ => buf.resize(n, 0),
    }
}

/// Reference length of a CIGAR string (the MC tag).
fn cigar_ref_len(cigar: &str) -> Result<u64> {
    let mut total = 0;
    let mut num = 0u64;
    for c in cigar.bytes() {
        match c {
            b'0'..=b'9' => num = num * 10 + (c - b'0') as u64,
            b'M' | b'D' | b'N' | b'=' | b'X' => {
                total += num;
                num = 0
            }
            b'I' | b'S' | b'H' | b'P' => num = 0,
            _ => bail!("bad MC tag: {cigar}"),
        }
    }
    Ok(total)
}

pub fn bases_header(cfg: &Config, version: &str) -> String {
    let join = |v: &[&str]| v.join(",");
    format!(
        "#duplex-errors {version}\n#cycle_bins\t{}\n#frag_end_bins\t{}\n#family_bins\t{}\n#strand_depth_bins\t{}\n\
            #agreement_bins\t{}\n#repeat_classes\t{}\n",
        join(CYCLE.labels),
        join(&bins::FRAG_LABELS),
        join(FAMILY.labels),
        join(DEPTH.labels),
        join(&AGREEMENT),
        cfg.classes.join(",")
    )
}

pub fn base_char(i: usize) -> char {
    BASES[i] as char
}
