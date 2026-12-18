//! The scanner on the synthetic BAM (python/make_synthetic.py) must write exactly the oracle's output
//! (tests/data/expected, made with python/duplex_errors_oracle.py), whatever the shard and thread
//! counts, and must stop on a BAM whose per-base tags are flipped or shorter than SEQ.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data");

fn out_dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    fs::create_dir_all(&d).unwrap();
    d
}

fn run(bam: &str, prefix: &Path, extra: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_duplex-errors"))
        .args([
            "--bam",
            &format!("{DATA}/{bam}"),
            "--reference",
            &format!("{DATA}/ref.fa"),
        ])
        .args(["--negative-bed", &format!("{DATA}/negative.bed")])
        .args([
            "--out-prefix",
            prefix.to_str().unwrap(),
            "--spot-check-every",
            "1",
        ])
        .args(extra)
        .output()
        .unwrap()
}

/// File content without the '#' header lines (they carry the tool version).
fn body(path: &Path) -> String {
    let mut s = String::new();
    if path.extension().is_some_and(|e| e == "gz") {
        flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
            .read_to_string(&mut s)
            .unwrap();
    } else {
        s = fs::read_to_string(path).unwrap();
    }
    s.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// The scanner on the synthetic BAM with the options the oracle's expected output was made with.
fn run_synthetic(prefix: &Path, threads: &str, shards: &str, extra: &[&str]) {
    let out = run(
        "synthetic.bam",
        prefix,
        &[
            &[
                "--strata-bed",
                &format!("{DATA}/strata.bed"),
                "--excludelist-bed",
                &format!("{DATA}/excludelist.bed"),
                "--target-bed",
                &format!("{DATA}/target.bed"),
                "--min-mapq",
                "20",
                "--expect-min-baseq",
                "50",
                "--threads",
                threads,
                "--shards",
                shards,
            ],
            extra,
        ]
        .concat(),
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn assert_matches_oracle(prefix: &Path, file: &str, expected: &str, what: &str) {
    let got = body(&PathBuf::from(format!("{}.{file}", prefix.display())));
    let want = body(&Path::new(DATA).join("expected").join(expected));
    assert!(got == want, "{file} differs from the oracle ({what})");
}

#[test]
fn matches_oracle_for_any_sharding() {
    for (threads, shards) in [("1", "1"), ("1", "2"), ("4", "3"), ("8", "64")] {
        let prefix = out_dir(&format!("t{threads}_s{shards}")).join("syn");
        run_synthetic(&prefix, threads, shards, &[]);
        for (file, expected) in [
            ("counts.tsv.gz", "counts.tsv"),
            ("events.tsv.gz", "events.tsv"),
            ("sites.tsv.gz", "sites.tsv"),
            ("blocks.tsv.gz", "blocks.tsv"),
            ("depth_hist.tsv.gz", "depth_hist.tsv"),
            ("depth.tsv.gz", "depth.tsv"),
            ("qc.tsv", "qc.tsv"),
        ] {
            assert_matches_oracle(
                &prefix,
                file,
                expected,
                &format!("threads {threads}, shards {shards}"),
            );
        }
    }
}

#[test]
fn depth_file_only_up_to_the_cap() {
    // the negative space has 2,003 bp: at the cap the file is written, below it not, and the
    // depth histogram is written either way; a file from an earlier run is removed
    for (cap, written) in [("2003", true), ("2002", false)] {
        let prefix = out_dir(&format!("cap{cap}")).join("syn");
        let depth = PathBuf::from(format!("{}.depth.tsv.gz", prefix.display()));
        fs::write(&depth, "stale").unwrap();
        run_synthetic(&prefix, "2", "3", &["--depth-positions-max", cap]);
        assert_matches_oracle(
            &prefix,
            "depth_hist.tsv.gz",
            "depth_hist.tsv",
            &format!("cap {cap}"),
        );
        assert_eq!(depth.exists(), written, "cap {cap}");
        if written {
            assert_matches_oracle(&prefix, "depth.tsv.gz", "depth.tsv", &format!("cap {cap}"));
        }
    }
}

#[test]
fn stops_on_flipped_tags() {
    let out = run("synthetic_prefix.bam", &out_dir("prefix").join("syn"), &[]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("not in SEQ's orientation"));
}

#[test]
fn stops_on_short_tag() {
    let out = run("synthetic_badlen.bam", &out_dir("badlen").join("syn"), &[]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("tag ad has 49 values but SEQ has 50 bases")
    );
}

#[test]
fn rejects_overlapping_bed() {
    let dir = out_dir("badbed");
    let bed = dir.join("overlap.bed");
    fs::write(&bed, "chr1\t100\t200\nchr1\t150\t300\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_duplex-errors"))
        .args([
            "--bam",
            &format!("{DATA}/synthetic.bam"),
            "--reference",
            &format!("{DATA}/ref.fa"),
        ])
        .args([
            "--negative-bed",
            bed.to_str().unwrap(),
            "--out-prefix",
            dir.join("x").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("overlapping intervals"));
}
