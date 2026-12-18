#!/usr/bin/env python3
"""
Write the synthetic test data of the duplex-errors scanner: a small reference, a coordinate-sorted
duplex consensus BAM with fgbio-style per-base tags, the BED files, two broken BAMs (per-base tags
flipped on reverse reads as before the fgbio fix, and a tag shorter than SEQ) and expectations.json,
the known answers that check_synthetic.py tests the oracle's output against.

Usage: make_synthetic.py <out_dir>
"""

import array
import json
import os
import random
import sys

import pysam

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
rng = random.Random(20261216)

# ---- reference: chr2:1000 is an N, so the one-base negative-space interval there counts nothing
CONTIGS = {"chr1": 2000, "chr2": 1500}
REF = {c: [rng.choice("ACGT") for _ in range(n)] for c, n in CONTIGS.items()}
REF["chr2"][1000] = "N"
REF = {c: "".join(s) for c, s in REF.items()}
with open(f"{OUT}/ref.fa", "w") as fh:
    for c, s in REF.items():
        fh.write(f">{c}\n")
        for i in range(0, len(s), 60):
            fh.write(s[i : i + 60] + "\n")
pysam.faidx(f"{OUT}/ref.fa")


def write_bed(name, rows):
    with open(f"{OUT}/{name}", "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


# chr2:1001 (next to the N) and chr2:1499 (the contig's last base) have an N in their trinucleotide context
NEG = [
    ("chr1", 100, 1300),
    ("chr1", 1400, 1500),
    ("chr2", 200, 900),
    ("chr2", 1000, 1001),
    ("chr2", 1001, 1002),
    ("chr2", 1499, 1500),
]
write_bed("negative.bed", NEG)
write_bed("excludelist.bed", [("chr1", 500, 505)])
# chr1:650-700 is in both classes: the first match (homopolymer) wins
write_bed(
    "strata.bed",
    [("chr1", 600, 700, "homopolymer"), ("chr1", 650, 750, "tandem_repeat"), ("chr2", 300, 400, "tandem_repeat")],
)
write_bed("target.bed", [("chr1", 0, 1000), ("chr2", 0, 1500)])


def in_neg(c, p):
    return any(c == bc and s <= p < e for bc, s, e in NEG)


def other(base, *avoid):
    return next(b for b in "ACGT" if b != base and b not in avoid)


header = {
    "HD": {"VN": "1.6", "SO": "coordinate"},
    "SQ": [{"SN": c, "LN": n} for c, n in CONTIGS.items()],
    "RG": [{"ID": "A", "SM": "synthetic"}],
}
TID = {c: i for i, c in enumerate(CONTIGS)}
OPS = {"M": 0, "I": 1, "D": 2, "S": 4, "H": 5}


def parse_cigar(s):
    out, num = [], ""
    for ch in s:
        if ch.isdigit():
            num += ch
        else:
            out.append((OPS[ch], int(num)))
            num = ""
    return out


def ref_span(cigar):
    return sum(n for op, n in cigar if op in (0, 2))


class Read:
    """One consensus record; SEQ and the per-base tags are in reference orientation (post-fix)."""

    def __init__(self, name, contig, pos, cigar="60M", reverse=False, family=8, mapq=60, flag_extra=0):
        self.name, self.contig, self.pos, self.reverse = name, contig, pos, reverse
        self.cigar = parse_cigar(cigar)
        self.family, self.mapq, self.flag_extra = family, mapq, flag_extra
        seq, self.qpos_ref = [], {}
        r = pos
        for op, n in self.cigar:
            if op == 0:
                for _ in range(n):
                    self.qpos_ref[len(seq)] = r
                    seq.append(REF[contig][r] if REF[contig][r] != "N" else "A")
                    r += 1
            elif op in (1, 4):
                seq.extend(rng.choice("ACGT") for _ in range(n))
            elif op == 2:
                r += n
        self.seq = seq
        n = len(seq)
        self.qual = [90] * n
        self.ac, self.bc = list(seq), list(seq)
        self.ad = [rng.randint(1, 12) for _ in range(n)]
        self.bd = [rng.randint(0, 7) for _ in range(n)]
        self.single_strand = False
        self.mate = None
        self.paired = False
        self.read1 = False

    def sub(self, qpos, alt=None, ac="alt", bc="alt"):
        """Substitute the base at qpos; ac/bc are 'alt', 'ref' or 'third' (a base that is neither)."""
        refb = self.seq[qpos]
        alt = alt or other(refb)
        third = other(refb, alt)
        self.seq[qpos] = alt
        self.ac[qpos] = {"alt": alt, "ref": refb, "third": third}[ac]
        self.bc[qpos] = {"alt": alt, "ref": refb, "third": third}[bc]
        return alt

    def end(self):
        return self.pos + ref_span(self.cigar)

    def to_pysam(self, flip_reverse_tags=False, short_tag=False):
        a = pysam.AlignedSegment()
        a.query_name = self.name
        a.query_sequence = "".join(self.seq)
        a.flag = (0x10 if self.reverse else 0) | self.flag_extra
        a.reference_id = TID[self.contig]
        a.reference_start = self.pos
        a.mapping_quality = self.mapq
        a.cigartuples = self.cigar
        a.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in self.qual))
        if self.paired:
            m = self.mate
            a.flag |= 0x1 | (0x40 if self.read1 else 0x80)
            if m is None:
                a.flag |= 0x8
                a.next_reference_id, a.next_reference_start = a.reference_id, self.pos
            else:
                a.flag |= 0x20 if m.reverse else 0
                a.next_reference_id, a.next_reference_start = TID[m.contig], m.pos
                a.set_tag("MC", "".join(f"{n}{'MIDNSHP=X'[op]}" for op, n in m.cigar))
                if m.contig == self.contig:
                    a.flag |= 0x2
                    left, right = min(self.pos, m.pos), max(self.end(), m.end())
                    leftmost = self.pos < m.pos or (self.pos == m.pos and self.read1)
                    a.template_length = (right - left) * (1 if leftmost else -1)
        ac, bc, ad, bd = "".join(self.ac), "".join(self.bc), list(self.ad), list(self.bd)
        if flip_reverse_tags and self.reverse:
            ac, bc, ad, bd = ac[::-1], bc[::-1], ad[::-1], bd[::-1]
        if short_tag:
            ad = ad[:-1]
        a.set_tag("cD", self.family)
        a.set_tag("aD", max(ad) if ad else 0)
        a.set_tag("ad", array.array("h", ad))
        a.set_tag("ac", ac)
        if not self.single_strand:
            a.set_tag("bD", max(bd))
            a.set_tag("bd", array.array("h", bd))
            a.set_tag("bc", bc)
        a.set_tag("RG", "A")
        return a


reads = []
used = set()  # positions with a planted or background mismatch, kept apart so sites stay predictable
expect_events, expect_absent = [], []


def pair(name, contig, pos1, cigar1, pos2, cigar2, r1_reverse=False, **kw):
    r1 = Read(name, contig, pos1, cigar1, reverse=r1_reverse, **kw)
    r2 = Read(name, contig, pos2, cigar2, reverse=not r1_reverse, **kw)
    r1.paired = r2.paired = True
    r1.read1 = True
    r1.mate, r2.mate = r2, r1
    reads.extend([r1, r2])
    return r1, r2


def plant(read, qpos, ac="alt", bc="alt", alt=None, expect=None):
    p = read.qpos_ref[qpos]
    used.add((read.contig, p))
    a = read.sub(qpos, alt=alt, ac=ac, bc=bc)
    if expect is None:
        expect_absent.append(dict(contig=read.contig, pos=p + 1, name=read.name))
    else:
        expect_events.append(dict(contig=read.contig, pos=p + 1, alt=a, name=read.name, **expect))
    return a


# A: forward R1, both strands agree with the error
r1, r2 = pair("caseA", "chr1", 150, "60M", 240, "60M", family=5)
plant(
    r1,
    10,
    expect=dict(
        cycle=10, frag_end_dist=10, read="R1", strand="+", agreement="both_agree", family=5, repeat_class="none"
    ),
)
# A2: a leading hard clip counts towards the cycle
r = Read("caseA2", "chr1", 200, "3H50M", family=4)
reads.append(r)
plant(
    r,
    0,
    expect=dict(
        cycle=3, frag_end_dist="NA", read="SE", strand="+", agreement="both_agree", family=4, repeat_class="none"
    ),
)
# B: reverse R2 with a trailing hard clip; the cycle is counted from the read's 5' end (the right end)
r1, r2 = pair("caseB", "chr1", 300, "60M", 390, "55M5H", family=12)
plant(
    r2,
    50,
    ac="alt",
    bc="ref",
    expect=dict(
        cycle=9, frag_end_dist=4, read="R2", strand="-", agreement="one_disagrees", family=12, repeat_class="none"
    ),
)
# C: soft-clipped bases are not counted but count towards the cycle
r = Read("caseC", "chr1", 700, "5S50M", family=25)
reads.append(r)
r.sub(1)  # in the soft clip
plant(
    r,
    7,
    expect=dict(
        cycle=7,
        frag_end_dist="NA",
        read="SE",
        strand="+",
        agreement="both_agree",
        family=25,
        repeat_class="tandem_repeat",
    ),
)
# C2: chr1:660 is in both strata intervals; the first one in the file (homopolymer) is used
r = Read("caseC2", "chr1", 640, "30M", family=60)
reads.append(r)
plant(
    r,
    20,
    expect=dict(
        cycle=20,
        frag_end_dist="NA",
        read="SE",
        strand="+",
        agreement="both_agree",
        family=60,
        repeat_class="homopolymer",
    ),
)
# D: an N call (masked, Q2) and a low-quality (Q30) base
r = Read("caseD", "chr1", 800, "40M")
reads.append(r)
r.seq[3], r.qual[3], r.ac[3], r.bc[3] = "N", 2, "N", "N"
r.qual[6] = 30
# E: an insertion and a deletion in the negative space, and an error after the insertion
r = Read("caseE", "chr1", 850, "20M2I20M3D20M", family=9)
reads.append(r)
plant(
    r,
    25,
    expect=dict(
        cycle=25, frag_end_dist="NA", read="SE", strand="+", agreement="both_agree", family=9, repeat_class="none"
    ),
)
# F: filtered records (duplicate, secondary, QC fail, unmapped, MAPQ 10) and a counted supplementary one
for name, pos, extra, mapq in [
    ("caseF_dup", 900, 0x400, 60),
    ("caseF_sec", 910, 0x100, 60),
    ("caseF_qcfail", 920, 0x200, 60),
    ("caseF_unmapped", 930, 0x4, 0),
    ("caseF_mapq", 940, 0, 10),
]:
    r = Read(name, "chr1", pos, "20M", mapq=mapq, flag_extra=extra)
    reads.append(r)
    plant(r, 5)
r = Read("caseF_supp", "chr1", 950, "20M", flag_extra=0x800, family=6)
reads.append(r)
plant(
    r,
    5,
    expect=dict(
        cycle=5, frag_end_dist="NA", read="SE", strand="+", agreement="both_agree", family=6, repeat_class="none"
    ),
)
# G: overlapping mates: R2 bases inside R1's span are skipped (and counted as overlap bases)
r1, r2 = pair("caseG", "chr1", 1000, "60M", 1030, "60M", family=7)
plant(r2, 5)
plant(
    r2,
    40,
    expect=dict(
        cycle=19, frag_end_dist=19, read="R2", strand="-", agreement="both_agree", family=7, repeat_class="none"
    ),
)
# H: a germline SNV at chr2:500 (8 reads with the alt next to the background depth)
alt_h = other(REF["chr2"][500])
for i in range(8):
    r = Read(f"caseH_{i}", "chr2", 480 + i, "40M")
    reads.append(r)
    r.sub(500 - (480 + i), alt=alt_h)
used.add(("chr2", 500))
# I: a recurrent error that is not germline: 2 alt reads among 20 extra reference reads at chr2:600
for i in range(20):
    reads.append(Read(f"caseI_ref_{i}", "chr2", 585 + (i % 10), "30M"))
alt_i = other(REF["chr2"][600])
for i in range(2):
    r = Read(f"caseI_alt_{i}", "chr2", 590 + i, "30M", family=11)
    reads.append(r)
    plant(
        r,
        600 - (590 + i),
        alt=alt_i,
        expect=dict(
            cycle=10 - i,
            frag_end_dist="NA",
            read="SE",
            strand="+",
            agreement="both_agree",
            family=11,
            repeat_class="none",
        ),
    )
# J: an error at an excludelisted position
r = Read("caseJ", "chr1", 480, "40M")
reads.append(r)
plant(r, 22)
# K: mate on another contig: no fragment-end distance
r1 = Read("caseK", "chr1", 1100, "50M", family=21)
r2 = Read("caseK", "chr2", 1200, "50M", reverse=True, family=21)
r1.paired = r2.paired = True
r1.read1 = True
r1.mate, r2.mate = r2, r1
reads.extend([r1, r2])
plant(
    r1,
    30,
    expect=dict(
        cycle=30, frag_end_dist="NA", read="R1", strand="+", agreement="both_agree", family=21, repeat_class="none"
    ),
)
# R: a single-strand consensus (no b-strand tags): weaker-strand depth 0, bc counts as N
r = Read("caseR", "chr1", 1150, "40M", family=3)
r.single_strand = True
reads.append(r)
plant(
    r,
    10,
    expect=dict(
        cycle=10,
        frag_end_dist="NA",
        read="SE",
        strand="+",
        agreement="one_disagrees",
        family=3,
        repeat_class="none",
        bd=0,
        bc="N",
    ),
)
# T: the error disagrees with both strands
r = Read("caseT", "chr1", 1200, "40M", family=51)
reads.append(r)
plant(
    r,
    15,
    ac="ref",
    bc="third",
    expect=dict(
        cycle=15, frag_end_dist="NA", read="SE", strand="+", agreement="both_disagree", family=51, repeat_class="none"
    ),
)
# U: mate unmapped: no fragment-end distance; reverse read with a leading soft clip
r = Read("caseU", "chr2", 700, "4S40M", reverse=True, family=4)
r.paired, r.read1 = True, False
reads.append(r)
plant(
    r,
    4,
    expect=dict(
        cycle=39, frag_end_dist="NA", read="R2", strand="-", agreement="both_agree", family=4, repeat_class="none"
    ),
)

# ---- background: read pairs every 10 bp on both contigs (FR and, for every 7th pair, RF), with sparse errors
# whose rate falls with the support of the base, as in real duplex data: higher in small families and where the
# weaker strand has at most one read, and mostly transitions (C>T, G>A, ...)
families = [2, 4, 5, 7, 9, 15, 30, 60]
error_rate = {2: 1 / 40, 4: 1 / 90, 5: 1 / 120, 7: 1 / 180, 9: 1 / 250, 15: 1 / 350, 30: 1 / 500, 60: 1 / 600}
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def background_alt(refb):
    if rng.random() < 0.6:
        return TRANSITION[refb]
    return rng.choice([b for b in "ACGT" if b != refb and b != TRANSITION[refb]])


k = 0
for contig, length in CONTIGS.items():
    for s in range(0, length - 150, 10):
        rf = k % 7 == 3
        cig2 = "57M3H" if k % 5 == 0 else "60M"
        family = families[k % 8]
        r1, r2 = pair(f"bg_{contig}_{s}", contig, s, "60M", s + 90, cig2, r1_reverse=rf, family=family)
        for read in (r1, r2):
            for q, p in list(read.qpos_ref.items()):
                rate = error_rate[family] * (2 if min(read.ad[q], read.bd[q]) <= 1 else 1)
                if rng.random() < rate and (contig, p) not in used and in_neg(contig, p) and REF[contig][p] != "N":
                    used.add((contig, p))
                    read.sub(
                        q,
                        alt=background_alt(read.seq[q]),
                        ac=rng.choice(["alt", "alt", "alt", "ref"]),
                        bc=rng.choice(["alt", "alt", "alt", "third"]),
                    )
        k += 1

records = [r.to_pysam() for r in reads]


def write_bam(name, recs):
    tmp = f"{OUT}/{name}.unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", header=header) as out:
        for a in recs:
            out.write(a)
    pysam.sort("-o", f"{OUT}/{name}.bam", tmp)
    os.remove(tmp)
    pysam.index(f"{OUT}/{name}.bam")


write_bam("synthetic", records)
write_bam("synthetic_prefix", [r.to_pysam(flip_reverse_tags=True) for r in reads])
write_bam("synthetic_badlen", [r.to_pysam(short_tag=(r.name == "caseA2")) for r in reads])

expect = {
    "events": expect_events,
    "absent": expect_absent,
    "germline_site": {"contig": "chr2", "pos": 501, "alt": alt_h},
    "recurrent_site": {"contig": "chr2", "pos": 601, "alt": alt_i, "germline": 0},
    "excluded_positions": [["chr1", p + 1] for p in range(500, 505)],
    "qc": {
        "negative_space_bp": 2003,
        "negative_space_bp_outside_target": 400,
        "overlap_bases": 30,
        "insertions": 1,
        "deletions": 1,
        "n_bases": 1,
        "low_quality_bases": 1,
    },
}
with open(f"{OUT}/expectations.json", "w") as fh:
    json.dump(expect, fh, indent=1)
print(f"{len(records)} records, {len(expect_events)} planted errors expected, {len(used)} error positions")
