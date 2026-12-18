# duplex-errors

Per-base duplex error rate of an fgbio duplex consensus BAM over a
negative-space BED (positions asserted to be reference in the sample), with the
count of bases and mismatches broken down by the read and base features that
explain where errors occur. The [duplex-seq
pipeline](https://github.com/WEHIGenomicsRnD/duplex-seq-pipeline) runs it as
`DUPLEX_ERRORS` on the clipped consensus BAM when `--negative_space_bed` is
given; the pipeline's `bin/duplex_errors_summary.py` turns its output into
rates, intervals and the MultiQC section.

The scanner reads each BAM once, decodes the per-base tags of each read once,
and adds every base to a small count table; nothing per base is written.
`python/duplex_errors_oracle.py` is a slow Python and pysam implementation of
the same definition, used as the test oracle.

## Definition

A base is counted when all of these hold; it is a mismatch when the called base
differs from the reference.

1. The record is mapped, not secondary, not QC-failed and not a duplicate
   (supplementary records and orphans count, as with
   `samtools mpileup -A --ff UNMAP,SECONDARY,QCFAIL,DUP`), and its MAPQ is at
   least `--min-mapq` (the pipeline passes `--min_mapq`, as for variant
   calling).
2. The CIGAR operation is M, = or X.
3. The reference position is in the negative space, its reference base is A, C,
   G or T, and it is not in the excludelist.
4. The called base is A, C, G or T (FilterConsensusReads has masked low-quality
   bases to N) and its quality is at least `--min-baseq` (default 0; for BAMs
   whose low-quality bases are not masked). Counted bases below
   `--expect-min-baseq` (the pipeline's `--min_base_quality`) are reported as
   `low_quality_bases`, which should be 0.
5. For read 2 of a pair, the position is not in the mate's reference span (from
   the mate position and the `MC` tag), so a base is counted once even if mates
   still overlap; such bases are reported as `overlap_bases`, which should be 0
   after `fgbio ClipBam`.
6. The position is not flagged germline: its most frequent alt base has at least
   `--germline-min-alt` (2) bases and more than `--germline-vaf` (0.2) of the
   counted bases there. Flagged positions are left out of the count table, the
   events and the blocks, and kept in the sites file.

With `--min-mapq 0 --min-baseq 10` the counted bases and mismatches equal those
of `samtools mpileup -A -d 0 -Q 10 --no-BAQ --ff UNMAP,SECONDARY,QCFAIL,DUP` at
every position (germline positions included), as `python/compare_mpileup.py`
checks.

### Breakdowns (count-table dimensions)

| Dimension                    | Source                                                                      | Bins                                                                            |
| ---------------------------- | --------------------------------------------------------------------------- | ------------------------------------------------------------------------------- |
| `ref`                        | reference base                                                              | A, C, G, T; with the alt columns, the 12 reference-strand substitution classes  |
| `cycle`                      | position in the read from its 5' end, soft and hard clips included          | 0, 1, 2, 3-4, 5-9, 10-19, 20-49, 50+                                            |
| `frag_end`                   | distance to the nearer end of the fragment `[min(POS, PNEXT), + abs(TLEN))` | as cycle, plus `unknown` (unpaired, mate unmapped or on another contig, TLEN 0) |
| `family`                     | `cD` (read-level maximum depth)                                             | 1-3, 4, 5, 6-7, 8-10, 11-20, 21-50, 51+                                         |
| `weak_depth`, `strong_depth` | `min` and `max` of `ad[i]`, `bd[i]` (0 when a tag is missing)               | 0, 1, 2, 3, 4-5, 6-10, 11+                                                      |
| `agreement`                  | `ac[i]` and `bc[i]` against the called base (N or missing disagrees)        | both_agree, one_disagrees, both_disagree                                        |
| `repeat_class`               | `--strata-bed` 4th column, first interval in the file wins                  | its classes plus `none`                                                         |

The per-base tags are indexed as SEQ (no flip on reverse reads) and must have
SEQ's length; fgbio's a/b labels are arbitrary, so only symmetric functions of
the two strands are used. The scanner stops when a tag's length differs from
SEQ's, and when SEQ differs from the duplex consensus (`ac` = `bc`) at more than
1% of the bases of a sample of reads (1 in `--spot-check-every`, picked by a
hash of the read name): both mean a BAM made before the fgbio tag-orientation
fix or not clipped with `--auto-clip-attributes`.

Insertions and deletions are counted (`insertions`, `deletions`) when the
reference base before them is in the negative space and not excluded, but no
indel rate is given.

## Outputs

Gzipped TSV files, each with `#` header lines (tool version and bins) before the
column names:

| File                         | Rows                                                                                                                                                                                                     |
| ---------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `<prefix>.counts.tsv.gz`     | one per non-empty count-table cell: the dimensions, `bases`, and the mismatches by alt base                                                                                                              |
| `<prefix>.events.tsv.gz`     | one per mismatching base: position, ref, alt, trinucleotide context, a hash of the read name, the unbinned breakdown values, `ac`/`bc`, MAPQ                                                             |
| `<prefix>.sites.tsv.gz`      | one per position with any alt base: depth, base counts, top alt fraction, germline flag                                                                                                                  |
| `<prefix>.blocks.tsv.gz`     | one per block of 1,000 consecutive negative-space positions of a contig: bases, mismatches (for the block bootstrap)                                                                                     |
| `<prefix>.depth_hist.tsv.gz` | one per trinucleotide context and depth: the number of positions with that context and duplex depth, depth 0 included                                                                                    |
| `<prefix>.depth.tsv.gz`      | one per position with depth 1 or more: position, ref, trinucleotide context, duplex depth; only when the negative space has at most `--depth-positions-max` bp (20,000,000)                              |
| `<prefix>.qc.tsv`            | key/value: negative-space bp (and bp outside `--target-bed`), covered bp, bases, mismatches, germline positions and bases, excluded, overlap, N and low-quality bases, indels, reads checked, spot check |

The depth histogram and the per-position depth cover exactly the positions of
the count table: in the negative space, with an A, C, G or T reference base, not
excluded and not germline. The depth of a position is its counted bases, so the
histogram's depth × positions sums to `bases_counted`. Trinucleotide contexts
(here and in the events) are on the reference strand, unfolded, with N beyond
the ends of a contig; fold them to the pyrimidine-centred classes downstream.
These two files give the expected number of errors per position under
independence, and the per-position depth across samples, for the recurrence
analysis of the duplex-seq pipeline.

## Sharding

The negative space of each contig is cut into blocks of 1,000 positions and
shards of whole blocks, which a work queue hands to the threads. A shard counts
only the bases at its own positions, so the shards add up without deduplication;
each read is checked (tag lengths, spot check, `reads_checked`) only by the
shard whose tile (the shards of a contig tile it from 0 to its end) holds the
read's start. After its pass a shard flags the germline positions from its
per-position base counts and re-reads only the reads over those positions to
take their bases out of the count table and blocks again. Outputs are sorted, so
they are byte-identical for any number of shards and threads.

## Build and test

```bash
cargo build --release   # target/release/duplex-errors
cargo test --release
```

rust-htslib builds htslib and its bindings, which needs a C compiler, libclang
and the zlib, bzip2 and lzma headers.

The container image (`Dockerfile`) has the scanner and Python with numpy, scipy
and pandas for the pipeline's summary and recurrence scripts. CI
(`.github/workflows/ci.yml`) runs `cargo fmt`, `clippy` and the tests, builds
the image and runs `tests/check_expected.sh` in it; publishing a GitHub release builds the image
and pushes it to `ghcr.io/wehigenomicsrnd/duplex-errors:<tag>`
(`.github/workflows/build-docker.yml`).

`cargo test` compares the scanner with the oracle's output on the synthetic BAM
in `tests/data` for several shard and thread counts, and checks that broken BAMs
are refused. To remake the test data and expectations (needs pysam):

```bash
python/make_synthetic.py tests/data
python/duplex_errors_oracle.py --bam tests/data/synthetic.bam --reference tests/data/ref.fa \
    --negative-bed tests/data/negative.bed --strata-bed tests/data/strata.bed \
    --excludelist-bed tests/data/excludelist.bed --target-bed tests/data/target.bed \
    --min-mapq 20 --expect-min-baseq 50 --spot-check-every 1 --out-prefix /tmp/syn
python/check_synthetic.py tests/data/expectations.json /tmp/syn    # the planted answers
for f in counts events sites blocks depth_hist depth; do zcat /tmp/syn.$f.tsv.gz | grep -v '^#' > tests/data/expected/$f.tsv; done
grep -v '^#' /tmp/syn.qc.tsv > tests/data/expected/qc.tsv
```

`python/run_in_container.sh` runs these with apptainer in the pysam container of
the duplex-seq pipeline's `GET_READ_INFO` module.
