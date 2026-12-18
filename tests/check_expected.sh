#!/usr/bin/env bash
# Run duplex-errors (from the PATH) on the synthetic BAM and compare its output with the oracle's
# (tests/data/expected), ignoring the '#' header lines. Used by CI inside the built container image.
# Usage: tests/check_expected.sh [out_dir]
set -euo pipefail
data=$(dirname "$0")/data
out=${1:-$(mktemp -d)}
duplex-errors --version
duplex-errors \
    --bam "$data/synthetic.bam" --reference "$data/ref.fa" --negative-bed "$data/negative.bed" \
    --strata-bed "$data/strata.bed" --excludelist-bed "$data/excludelist.bed" --target-bed "$data/target.bed" \
    --min-mapq 20 --expect-min-baseq 50 --spot-check-every 1 --threads 2 --out-prefix "$out/syn"
status=0
for f in counts events sites blocks depth_hist depth; do
    diff <(zcat "$out/syn.$f.tsv.gz" | grep -v '^#') "$data/expected/$f.tsv" > /dev/null || { echo "differs: $f"; status=1; }
done
diff <(grep -v '^#' "$out/syn.qc.tsv") "$data/expected/qc.tsv" > /dev/null || { echo "differs: qc"; status=1; }
# a BAM with the per-base tags flipped on reverse reads must be refused
if duplex-errors --bam "$data/synthetic_prefix.bam" --reference "$data/ref.fa" --negative-bed "$data/negative.bed" \
    --spot-check-every 1 --out-prefix "$out/prefix" 2> /dev/null; then
    echo "the pre-fix BAM was not refused"
    status=1
fi
[ $status -eq 0 ] && echo "ok: output matches the oracle"
exit $status
