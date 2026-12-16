#!/usr/bin/env python3
"""
Compare the oracle's per-position bases and mismatches (--dump-depth) with samtools mpileup output.

Usage: samtools mpileup -A -d 0 -q <min_mapq> -Q <min_baseq> --no-BAQ --ff UNMAP,SECONDARY,QCFAIL,DUP \\
        -f ref.fa -l negative.bed in.bam | compare_mpileup.py oracle_depth.tsv
"""

import re
import sys

oracle = {}
for line in open(sys.argv[1]):
    c, p, n, m = line.split("\t")
    oracle[(c, int(p))] = (int(n), int(m))

pileup = {}
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    if f[2].upper() not in "ACGT":
        continue
    bases = re.sub(r"\^.", "", f[4]).replace("$", "")
    # remove indel markers (+3ACG / -2TT)
    out, i = [], 0
    while i < len(bases):
        ch = bases[i]
        if ch in "+-":
            j = i + 1
            while bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1 : j])
            continue
        out.append(ch)
        i += 1
    n = sum(1 for ch in out if ch in ".,ACGTacgt")
    m = sum(1 for ch in out if ch in "ACGTacgt")
    if n:
        pileup[(f[0], int(f[1]))] = (n, m)

keys = sorted(set(oracle) | set(pileup))
diff = [(k, oracle.get(k), pileup.get(k)) for k in keys if oracle.get(k) != pileup.get(k)]
tot_o = [sum(v[i] for v in oracle.values()) for i in (0, 1)]
tot_p = [sum(v[i] for v in pileup.values()) for i in (0, 1)]
print(
    f"positions: oracle {len(oracle)}, mpileup {len(pileup)}; bases {tot_o[0]} vs {tot_p[0]}; "
    f"mismatches {tot_o[1]} vs {tot_p[1]}; differing positions {len(diff)}"
)
for k, o, p in diff[:20]:
    print(f"  {k}: oracle {o}, mpileup {p}")
sys.exit(1 if diff else 0)
