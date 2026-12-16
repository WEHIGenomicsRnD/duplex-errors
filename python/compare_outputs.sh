#!/usr/bin/env bash
# Compare two sets of duplex-errors outputs (prefix A and prefix B), ignoring the '#' header lines.
set -uo pipefail
status=0
for f in counts.tsv.gz events.tsv.gz sites.tsv.gz blocks.tsv.gz qc.tsv; do
    if ! diff <(zcat -f "$1.$f" | grep -v '^#') <(zcat -f "$2.$f" | grep -v '^#') > /dev/null; then
        echo "differs: $f"
        diff <(zcat -f "$1.$f" | grep -v '^#') <(zcat -f "$2.$f" | grep -v '^#') | head -10
        status=1
    fi
done
exit $status
