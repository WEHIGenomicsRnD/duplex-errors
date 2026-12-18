//! duplex-errors: per-base duplex error rate of an fgbio duplex consensus BAM over a negative-space
//! BED, broken down by the read and base features that explain where errors occur. See README.md.

mod bed;
mod bins;
mod scan;

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use anyhow::{bail, Context, Result};
use clap::Parser;
use flate2::write::GzEncoder;
use flate2::Compression;
use rust_htslib::bam::{self, Read};
use rust_htslib::faidx;

use bed::{read_bed, IntervalIndex};
use bins::{cell_key, table_dims, AGREEMENT, CYCLE, DEPTH, FAMILY, FRAG_LABELS};
use scan::{base_char, Acc, Config, Qc, Shard, Worker, BLOCK_SIZE};

const VERSION: &str = env!("CARGO_PKG_VERSION");

#[derive(Parser)]
#[command(version, about)]
struct Args {
    /// Coordinate-sorted, indexed fgbio duplex consensus BAM (overlapping mates clipped)
    #[arg(long)]
    bam: String,
    /// Reference FASTA with a .fai index
    #[arg(long)]
    reference: String,
    /// Negative space: positions asserted to be reference in the sample (sorted, non-overlapping BED)
    #[arg(long)]
    negative_bed: String,
    /// Prefix of the output files
    #[arg(long)]
    out_prefix: String,
    /// BED whose 4th column names a class (homopolymer, tandem repeat, ...); first match wins
    #[arg(long)]
    strata_bed: Option<String>,
    /// BED of positions to leave out (known recurrent sites, panel of normals, ...)
    #[arg(long)]
    excludelist_bed: Option<String>,
    /// Target regions: report how much of the negative space lies outside them
    #[arg(long)]
    target_bed: Option<String>,
    /// A position whose top alt base has more than this fraction of the bases is flagged germline
    #[arg(long, default_value_t = 0.2)]
    germline_vaf: f64,
    /// ... and at least this many bases
    #[arg(long, default_value_t = 2)]
    germline_min_alt: u32,
    /// Minimum mapping quality of a read
    #[arg(long, default_value_t = 0)]
    min_mapq: u8,
    /// Minimum base quality of a counted base (for BAMs whose low-quality bases are not masked to N)
    #[arg(long, default_value_t = 0)]
    min_baseq: u8,
    /// Base quality every counted base is expected to have (FilterConsensusReads --min-base-quality):
    /// counted bases below it are reported as low_quality_bases
    #[arg(long, default_value_t = 0)]
    expect_min_baseq: u8,
    /// Check SEQ against the duplex consensus (ac = bc) on 1 in this many reads (0: off)
    #[arg(long, default_value_t = 1000)]
    spot_check_every: u64,
    /// Fail when SEQ disagrees with the duplex consensus at more than this fraction of checked bases
    #[arg(long, default_value_t = 0.01)]
    spot_check_max_disagree: f64,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Number of shards (default: about 4 per thread, capped by --max-shard-bp)
    #[arg(long)]
    shards: Option<usize>,
    /// Maximum negative-space bases per shard
    #[arg(long, default_value_t = 1_000_000)]
    max_shard_bp: u64,
    /// Write the per-position depth file only when the negative space has at most this many bp
    #[arg(long, default_value_t = 20_000_000)]
    depth_positions_max: u64,
}

fn main() {
    if let Err(e) = run(Args::parse()) {
        eprintln!("duplex-errors: error: {e:#}");
        std::process::exit(1);
    }
}

fn run(a: Args) -> Result<()> {
    let header = bam::IndexedReader::from_path(&a.bam)
        .with_context(|| format!("cannot open {} (indexed)", a.bam))?;
    let hv = header.header();
    let n_tids = hv.target_count() as usize;
    let mut contigs: HashMap<String, (usize, u64)> = HashMap::new();
    let mut names = Vec::with_capacity(n_tids);
    let mut lengths = Vec::with_capacity(n_tids);
    for tid in 0..n_tids {
        let name = String::from_utf8_lossy(hv.tid2name(tid as u32)).to_string();
        let len = hv.target_len(tid as u32).unwrap();
        contigs.insert(name.clone(), (tid, len));
        names.push(name);
        lengths.push(len);
    }
    drop(header);

    let fasta = faidx::Reader::from_path(&a.reference)
        .with_context(|| format!("cannot open {}", a.reference))?;
    let neg = read_bed(&a.negative_bed, &contigs, n_tids, false, true)?;
    for tid in 0..n_tids {
        if neg.per_tid[tid].is_empty() {
            continue;
        }
        let flen = fasta.fetch_seq_len(&names[tid]);
        if flen != lengths[tid] {
            bail!(
                "contig '{}' has length {} in the BAM header but {} in the reference",
                names[tid],
                lengths[tid],
                flen as i64
            );
        }
    }
    drop(fasta);
    let excl = a
        .excludelist_bed
        .as_deref()
        .map(|p| read_bed(p, &contigs, n_tids, false, false))
        .transpose()?;
    let strata = a
        .strata_bed
        .as_deref()
        .map(|p| read_bed(p, &contigs, n_tids, true, false))
        .transpose()?;
    let target = a
        .target_bed
        .as_deref()
        .map(|p| read_bed(p, &contigs, n_tids, false, false))
        .transpose()?;

    let classes = strata
        .as_ref()
        .map_or(vec!["none".to_string()], |s| s.classes.clone());
    let negative_bp: u64 = neg
        .per_tid
        .iter()
        .flatten()
        .map(|iv| iv.end - iv.start)
        .sum();
    let write_depth = negative_bp <= a.depth_positions_max;
    if !write_depth {
        eprintln!(
            "duplex-errors: the negative space has {negative_bp} bp, more than --depth-positions-max {}: \
                {}.depth.tsv.gz is not written",
            a.depth_positions_max, a.out_prefix
        );
    }
    let cfg = Config {
        min_mapq: a.min_mapq,
        min_baseq: a.min_baseq,
        expect_min_baseq: a.expect_min_baseq,
        germline_vaf: a.germline_vaf,
        germline_min_alt: a.germline_min_alt,
        spot_check_every: a.spot_check_every,
        write_depth,
        dims: table_dims(classes.len()),
        classes,
    };

    let shards = plan_shards(&neg.per_tid, &names, &lengths, &a);
    let outside_target = target.as_ref().map(|t| {
        (0..n_tids)
            .map(|tid| bed::count_outside(&neg.per_tid[tid], &t.per_tid[tid]))
            .sum::<u64>()
    });
    let excl_idx: Vec<Option<IntervalIndex>> = (0..n_tids)
        .map(|tid| {
            excl.as_ref()
                .map(|b| IntervalIndex::new(b.per_tid[tid].clone()))
        })
        .collect();
    let strata_idx: Vec<Option<IntervalIndex>> = (0..n_tids)
        .map(|tid| {
            strata
                .as_ref()
                .map(|b| IntervalIndex::new(b.per_tid[tid].clone()))
        })
        .collect();

    // a work queue of shards; each thread sums into its own accumulator
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Acc>> = Mutex::new(Vec::new());
    std::thread::scope(|s| -> Result<()> {
        let handles: Vec<_> = (0..a.threads.max(1))
            .map(|_| {
                s.spawn(|| -> Result<()> {
                    let mut w = Worker::new(&cfg, &a.bam, &a.reference)?;
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(shard) = shards.get(i) else { break };
                        let t = shard.tid as usize;
                        w.run(shard, excl_idx[t].as_ref(), strata_idx[t].as_ref())
                            .with_context(|| {
                                format!(
                                    "shard {}:{}-{}",
                                    shard.contig, shard.tile_start, shard.tile_end
                                )
                            })?;
                    }
                    results.lock().unwrap().push(w.acc);
                    Ok(())
                })
            })
            .collect();
        for h in handles {
            h.join().expect("worker thread panicked")?;
        }
        Ok(())
    })?;

    // merge
    let n_cells: usize = cfg.dims.iter().product();
    let mut total = Acc::new(n_cells);
    let results = results.into_inner().unwrap();
    // the per-position rows can be large: allocate them once rather than growing by doubling
    total
        .depth_rows
        .reserve_exact(results.iter().map(|a| a.depth_rows.len()).sum());
    for acc in results {
        for (t, v) in total.bases.iter_mut().zip(&acc.bases) {
            *t += v;
        }
        for (cell, mm) in acc.mismatches {
            let e = total.mismatches.entry(cell).or_insert([0; 4]);
            for i in 0..4 {
                e[i] += mm[i];
            }
        }
        total.events.extend(acc.events);
        total.sites.extend(acc.sites);
        total.blocks.extend(acc.blocks);
        for (k, v) in acc.depth_hist {
            *total.depth_hist.entry(k).or_insert(0) += v;
        }
        total.depth_rows.extend(acc.depth_rows);
        total.qc.add(&acc.qc);
    }
    let qc = &total.qc;
    if qc.spot_check_positions > 0
        && qc.spot_check_disagreements as f64 / qc.spot_check_positions as f64
            > a.spot_check_max_disagree
    {
        bail!(
            "SEQ differs from the duplex consensus (ac = bc) at {} of {} checked bases: the per-base tags are not in \
                SEQ's orientation (a BAM made before the fgbio tag-orientation fix?)",
            qc.spot_check_disagreements,
            qc.spot_check_positions
        );
    }
    write_outputs(
        &a.out_prefix,
        &cfg,
        &names,
        &mut total,
        negative_bp,
        outside_target,
    )
}

/// Shards of whole 1 kb blocks on one contig. The tiles of a contig's shards cover the whole contig,
/// so every read is checked once, in the shard whose tile holds its start.
fn plan_shards(
    neg: &[Vec<bed::Interval>],
    names: &[String],
    lengths: &[u64],
    a: &Args,
) -> Vec<Shard> {
    let n_blocks: Vec<u64> = neg
        .iter()
        .map(|ivs| {
            ivs.iter()
                .map(|iv| iv.end - iv.start)
                .sum::<u64>()
                .div_ceil(BLOCK_SIZE)
        })
        .collect();
    let total_blocks: u64 = n_blocks.iter().sum();
    let wanted = a.shards.unwrap_or(4 * a.threads.max(1)).max(1) as u64;
    let mut per_shard = total_blocks.div_ceil(wanted).max(1);
    if a.shards.is_none() {
        per_shard = per_shard.min((a.max_shard_bp / BLOCK_SIZE).max(1));
    }

    let mut shards = Vec::new();
    for (tid, ivs) in neg.iter().enumerate() {
        if ivs.is_empty() {
            continue;
        }
        let n_pos: u64 = ivs.iter().map(|iv| iv.end - iv.start).sum();
        let first_shard = shards.len();
        let mut b0 = 0;
        while b0 < n_blocks[tid] {
            let b1 = (b0 + per_shard).min(n_blocks[tid]);
            let (i0, i1) = (b0 * BLOCK_SIZE, (b1 * BLOCK_SIZE).min(n_pos));
            let mut sivs = Vec::new();
            let mut cum = 0;
            for iv in ivs {
                let len = iv.end - iv.start;
                let (s, e) = (cum.max(i0), (cum + len).min(i1));
                if s < e {
                    sivs.push((iv.start + s - cum, iv.start + e - cum, s - i0));
                }
                cum += len;
            }
            shards.push(Shard {
                tid: tid as u32,
                contig: names[tid].clone(),
                contig_len: lengths[tid],
                i0,
                i1,
                b0,
                tile_start: if shards.len() == first_shard {
                    0
                } else {
                    sivs[0].0
                },
                tile_end: 0,
                ivs: sivs,
            });
            b0 = b1;
        }
        let last = shards.len() - 1;
        for k in first_shard..last {
            shards[k].tile_end = shards[k + 1].ivs[0].0;
        }
        shards[last].tile_end = lengths[tid];
    }
    shards
}

/// Rows sorted by contig and position, after the header lines and the column names.
fn write_rows(
    w: &mut impl Write,
    header: &str,
    cols: &str,
    rows: &mut [(u32, u64, String)],
) -> Result<()> {
    rows.sort();
    w.write_all(header.as_bytes())?;
    writeln!(w, "{cols}")?;
    for (_, _, line) in rows.iter() {
        writeln!(w, "{line}")?;
    }
    Ok(())
}

fn gz_writer(path: &str) -> Result<GzEncoder<BufWriter<File>>> {
    let f = File::create(path).with_context(|| format!("cannot write {path}"))?;
    Ok(GzEncoder::new(BufWriter::new(f), Compression::default()))
}

fn write_outputs(
    prefix: &str,
    cfg: &Config,
    names: &[String],
    t: &mut Acc,
    negative_bp: u64,
    outside_target: Option<u64>,
) -> Result<()> {
    let header = scan::bases_header(cfg, VERSION);

    let mut w = gz_writer(&format!("{prefix}.counts.tsv.gz"))?;
    w.write_all(header.as_bytes())?;
    writeln!(
        w,
        "ref\tcycle\tfrag_end\tfamily\tweak_depth\tstrong_depth\tagreement\trepeat_class\tbases\talt_A\talt_C\talt_G\talt_T"
    )?;
    let (mut n_bases, mut n_mm) = (0u64, 0u64);
    for (cell, &bases) in t.bases.iter().enumerate() {
        if bases == 0 {
            continue;
        }
        let k = cell_key(&cfg.dims, cell);
        let mm = t.mismatches.get(&cell).copied().unwrap_or([0; 4]);
        n_bases += bases;
        n_mm += mm.iter().sum::<u64>();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            base_char(k[0]),
            CYCLE.labels[k[1]],
            FRAG_LABELS[k[2]],
            FAMILY.labels[k[3]],
            DEPTH.labels[k[4]],
            DEPTH.labels[k[5]],
            AGREEMENT[k[6]],
            cfg.classes[k[7]],
            bases,
            mm[0],
            mm[1],
            mm[2],
            mm[3]
        )?;
    }
    w.finish()?;

    let mut w = gz_writer(&format!("{prefix}.events.tsv.gz"))?;
    write_rows(
        &mut w,
        &header,
        "contig\tpos\tref\talt\tcontext\tread_hash\tstrand\tread\tcycle\tfrag_end_dist\tfamily\tad\tbd\tac\tbc\trepeat_class\tmapq",
        &mut t.events,
    )?;
    w.finish()?;
    let mut w = gz_writer(&format!("{prefix}.sites.tsv.gz"))?;
    write_rows(
        &mut w,
        &header,
        "contig\tpos\tref\tdepth\tA\tC\tG\tT\talt_fraction\tgermline",
        &mut t.sites,
    )?;
    w.finish()?;
    let mut w = gz_writer(&format!("{prefix}.blocks.tsv.gz"))?;
    write_rows(
        &mut w,
        &header,
        "contig\tblock\tstart\tend\tpositions\tbases\tmismatches",
        &mut t.blocks,
    )?;
    w.finish()?;

    // contexts are on the reference strand, unfolded, so that both the reference-base and the
    // pyrimidine-centred classes can be made from them
    let mut w = gz_writer(&format!("{prefix}.depth_hist.tsv.gz"))?;
    w.write_all(header.as_bytes())?;
    writeln!(w, "context\tdepth\tpositions")?;
    for ((ctx, depth), positions) in &t.depth_hist {
        writeln!(w, "{}\t{depth}\t{positions}", String::from_utf8_lossy(ctx))?;
    }
    w.finish()?;
    let depth_path = format!("{prefix}.depth.tsv.gz");
    if cfg.write_depth {
        t.depth_rows.sort_unstable();
        let mut w = gz_writer(&depth_path)?;
        w.write_all(header.as_bytes())?;
        writeln!(w, "contig\tpos\tref\tcontext\tdepth")?;
        for &(tid, pos, ctx, depth) in &t.depth_rows {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{depth}",
                names[tid as usize],
                pos + 1,
                ctx[1] as char,
                String::from_utf8_lossy(&ctx)
            )?;
        }
        w.finish()?;
    } else {
        // above the cap: don't leave a file from an earlier run beside this run's outputs
        match std::fs::remove_file(&depth_path) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e).with_context(|| format!("cannot remove {depth_path}")),
        }
    }

    let q: &Qc = &t.qc;
    let mut w = BufWriter::new(File::create(format!("{prefix}.qc.tsv"))?);
    writeln!(w, "#duplex-errors {VERSION}\nkey\tvalue")?;
    let target = outside_target.map_or("NA".to_string(), |v| v.to_string());
    for (k, v) in [
        ("negative_space_bp", negative_bp.to_string()),
        ("negative_space_bp_outside_target", target),
        ("covered_bp", q.covered_bp.to_string()),
        ("bases_counted", n_bases.to_string()),
        ("mismatches", n_mm.to_string()),
        ("germline_positions", q.germline_positions.to_string()),
        (
            "germline_excluded_bases",
            q.germline_excluded_bases.to_string(),
        ),
        ("excludelist_bases", q.excludelist_bases.to_string()),
        ("overlap_bases", q.overlap_bases.to_string()),
        ("n_bases", q.n_bases.to_string()),
        ("low_quality_bases", q.low_quality_bases.to_string()),
        ("insertions", q.insertions.to_string()),
        ("deletions", q.deletions.to_string()),
        ("reads_checked", q.reads_checked.to_string()),
        ("spot_check_positions", q.spot_check_positions.to_string()),
        (
            "spot_check_disagreements",
            q.spot_check_disagreements.to_string(),
        ),
    ] {
        writeln!(w, "{k}\t{v}")?;
    }
    Ok(())
}
