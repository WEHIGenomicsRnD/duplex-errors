#!/usr/bin/env python3
"""
Reference implementation (test oracle) of the duplex-errors scanner.

It defines the metric: the Rust scanner must write the same count, event, site, block, depth
histogram, per-position depth and QC files (compared without the '#' header lines). It is slow (one Python loop per base) and keeps every base
in memory, so use it only on small test data. The definition is in ../README.md.
"""

import argparse
import gzip
import itertools
import sys
from collections import defaultdict

import pysam

VERSION = "oracle"

BASES = "ACGT"
CYCLE_BINS = [(0, "0"), (1, "1"), (2, "2"), (3, "3-4"), (5, "5-9"), (10, "10-19"), (20, "20-49"), (50, "50+")]
FRAG_BINS = CYCLE_BINS + [(None, "unknown")]
FAMILY_BINS = [(0, "1-3"), (4, "4"), (5, "5"), (6, "6-7"), (8, "8-10"), (11, "11-20"), (21, "21-50"), (51, "51+")]
DEPTH_BINS = [(0, "0"), (1, "1"), (2, "2"), (3, "3"), (4, "4-5"), (6, "6-10"), (11, "11+")]
AGREEMENT = ["both_agree", "one_disagrees", "both_disagree"]
BLOCK_SIZE = 1000
PER_BASE_TAGS = ("ad", "bd", "ae", "be", "ac", "bc", "aq", "bq")
CIGAR_M, CIGAR_I, CIGAR_D, CIGAR_S, CIGAR_H, CIGAR_EQ, CIGAR_X = 0, 1, 2, 4, 5, 7, 8
REF_CONSUMING = {0, 2, 3, 7, 8}
FLAG_FILTER = 0x4 | 0x100 | 0x200 | 0x400  # unmapped, secondary, QC fail, duplicate


def fail(msg):
    sys.exit(f"duplex-errors: error: {msg}")


def bin_index(value, bins):
    for i in range(len(bins) - 1, -1, -1):
        if bins[i][0] is not None and value >= bins[i][0]:
            return i
    return 0


def fnv1a64(data):
    h = 0xCBF29CE484222325
    for b in data:
        h ^= b
        h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h


def fraction6(num, den):
    """num/den rounded half up to 6 decimals, with integer arithmetic (the scanner does the same)."""
    v = (num * 2_000_000 + den) // (2 * den)
    return f"{v // 1_000_000}.{v % 1_000_000:06d}"


def read_bed(path, contigs, name_column=False, check_merged=False):
    """BED as {contig: [(start, end, name)]} in file order; contigs must be in the BAM header."""
    out = defaultdict(list)
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or (name_column and len(f) < 4):
                fail(f"{path}:{n}: expected {'4' if name_column else '3'} or more tab-separated columns")
            contig, start, end = f[0], int(f[1]), int(f[2])
            if contig not in contigs:
                fail(f"{path}:{n}: contig '{contig}' is not in the BAM header")
            if start < 0 or end > contigs[contig] or start >= end:
                fail(f"{path}:{n}: interval {contig}:{start}-{end} is empty or outside the contig")
            out[contig].append((start, end, f[3] if name_column else None))
    if check_merged:
        for contig, ivs in out.items():
            for (s0, e0, _), (s1, e1, _) in zip(ivs, ivs[1:]):
                if s1 < s0:
                    fail(f"{path}: not sorted ({contig}:{s1} after {contig}:{s0}); sort it with sort -k1,1 -k2,2n")
                if s1 < e0:
                    fail(f"{path}: overlapping intervals at {contig}:{s1}; merge it with bedtools merge")
    return out


def context(s, pos):
    """Reference-strand trinucleotide centred on pos, with N beyond the ends of the contig."""
    return (s[pos - 1] if pos > 0 else "N") + s[pos] + (s[pos + 1] if pos + 1 < len(s) else "N")


def ref_len(cigar):
    return sum(n for op, n in cigar if op in REF_CONSUMING)


def parse_cigar_string(s):
    ops = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "P": 6, "=": 7, "X": 8}
    out, num = [], ""
    for c in s:
        if c.isdigit():
            num += c
        else:
            out.append((ops[c], int(num)))
            num = ""
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--negative-bed", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--strata-bed")
    p.add_argument("--excludelist-bed")
    p.add_argument("--target-bed")
    p.add_argument("--germline-vaf", type=float, default=0.2)
    p.add_argument("--germline-min-alt", type=int, default=2)
    p.add_argument("--min-mapq", type=int, default=0)
    p.add_argument("--min-baseq", type=int, default=0)
    p.add_argument("--expect-min-baseq", type=int, default=0)
    p.add_argument("--spot-check-every", type=int, default=1000)
    p.add_argument("--spot-check-max-disagree", type=float, default=0.01)
    p.add_argument("--depth-positions-max", type=int, default=20_000_000)
    p.add_argument(
        "--dump-depth",
        help="also write contig, pos, bases and mismatches of every covered position "
        "before the germline exclusion (for the comparison with samtools mpileup)",
    )
    a = p.parse_args()

    bam = pysam.AlignmentFile(a.bam)
    fasta = pysam.FastaFile(a.reference)
    contigs = dict(zip(bam.references, bam.lengths))
    contig_order = {c: i for i, c in enumerate(bam.references)}
    for c, length in contigs.items():
        if c in fasta.references and fasta.get_reference_length(c) != length:
            fail(
                f"contig '{c}' has length {length} in the BAM header but {fasta.get_reference_length(c)} in the reference"
            )

    neg = read_bed(a.negative_bed, contigs, check_merged=True)
    for c in neg:
        if c not in fasta.references:
            fail(f"contig '{c}' of the negative-space BED is not in the reference")
    excl = read_bed(a.excludelist_bed, contigs) if a.excludelist_bed else {}
    strata = read_bed(a.strata_bed, contigs, name_column=True) if a.strata_bed else {}
    target = read_bed(a.target_bed, contigs) if a.target_bed else None

    # repeat classes in order of first appearance; 0 is "none"
    classes = ["none"]
    if a.strata_bed:
        with open(a.strata_bed) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                name = line.rstrip("\n").split("\t")[3]
                if name not in classes:
                    classes.append(name)
    if len(classes) > 255:
        fail("the strata BED has more than 254 classes")

    # per-position annotations
    neg_index = {}  # (contig, pos) -> index of the position within its contig's negative space
    for c in neg:
        i = 0
        for s, e, _ in neg[c]:
            for pos in range(s, e):
                neg_index[(c, pos)] = i
                i += 1
    excluded = {(c, pos) for c in excl for s, e, _ in excl[c] for pos in range(s, e)}
    pos_class = {}
    for c in strata:
        for s, e, name in strata[c]:
            for pos in range(s, e):
                pos_class.setdefault((c, pos), classes.index(name))
    neg_outside_target = None
    if target is not None:
        tset = {(c, pos) for c in target for s, e, _ in target[c] for pos in range(s, e)}
        neg_outside_target = sum(1 for k in neg_index if k not in tset)

    refseq = {c: fasta.fetch(c).upper() for c in neg}

    qc = defaultdict(int)
    candidates = []  # bases that pass every rule except the germline one
    indel_anchor = []  # (contig, pos, 'I'|'D')

    for contig in sorted(neg, key=contig_order.get):
        seq_ref = refseq[contig]
        for r in bam.fetch(contig):
            if r.flag & FLAG_FILTER or r.mapping_quality < a.min_mapq:
                continue
            seq = r.query_sequence
            n = len(seq)
            qc["reads_checked"] += 1
            for t in PER_BASE_TAGS:
                if r.has_tag(t) and len(r.get_tag(t)) != n:
                    fail(
                        f"read {r.query_name}: tag {t} has {len(r.get_tag(t))} values but SEQ has {n} bases; "
                        "the per-base tags must be clipped with SEQ (fgbio ClipBam --auto-clip-attributes)"
                    )
            if not r.has_tag("cD"):
                fail(f"read {r.query_name} has no cD tag; the input must be an fgbio duplex consensus BAM")
            ac = r.get_tag("ac") if r.has_tag("ac") else "N" * n
            bc = r.get_tag("bc") if r.has_tag("bc") else "N" * n
            ad = list(r.get_tag("ad")) if r.has_tag("ad") else [0] * n
            bd = list(r.get_tag("bd")) if r.has_tag("bd") else [0] * n
            name_hash = fnv1a64(r.query_name.encode())
            if a.spot_check_every > 0 and name_hash % a.spot_check_every == 0:
                for i in range(n):
                    if ac[i] == bc[i] and ac[i] != "N" and seq[i] != "N":
                        qc["spot_check_positions"] += 1
                        if seq[i] != ac[i]:
                            qc["spot_check_disagreements"] += 1

            family = r.get_tag("cD")
            quals = r.query_qualities
            cig = r.cigartuples
            lead_h = cig[0][1] if cig[0][0] == CIGAR_H else 0
            trail_h = cig[-1][1] if cig[-1][0] == CIGAR_H else 0
            rev = r.is_reverse
            frag = None
            if (
                r.is_paired
                and not r.mate_is_unmapped
                and r.next_reference_id == r.reference_id
                and r.template_length != 0
            ):
                fs = min(r.reference_start, r.next_reference_start)
                frag = (fs, fs + abs(r.template_length))
            mate_span = None
            if (
                r.is_paired
                and r.is_read2
                and not r.mate_is_unmapped
                and r.next_reference_id == r.reference_id
                and r.has_tag("MC")
            ):
                ms = r.next_reference_start
                mate_span = (ms, ms + ref_len(parse_cigar_string(r.get_tag("MC"))))
            read_label = "R1" if r.is_read1 else "R2" if r.is_read2 else "SE"
            strand = "-" if rev else "+"

            # indel events, anchored on the reference base before the event
            rpos = r.reference_start
            for op, length in cig:
                if op in (CIGAR_I, CIGAR_D):
                    key = (contig, rpos - 1)
                    if key in neg_index and key not in excluded:
                        qc["insertions" if op == CIGAR_I else "deletions"] += 1
                if op in REF_CONSUMING:
                    rpos += length

            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                key = (contig, rpos)
                if key not in neg_index:
                    continue
                refb = seq_ref[rpos]
                if refb not in BASES:
                    continue
                if mate_span and mate_span[0] <= rpos < mate_span[1]:
                    qc["overlap_bases"] += 1
                    continue
                base = seq[qpos]
                if base not in BASES:
                    qc["n_bases"] += 1
                    continue
                if quals[qpos] < a.min_baseq:
                    continue
                if key in excluded:
                    qc["excludelist_bases"] += 1
                    continue
                if quals[qpos] < a.expect_min_baseq:
                    qc["low_quality_bases"] += 1
                cycle = (lead_h + qpos) if not rev else (trail_h + n - 1 - qpos)
                fdist = None if frag is None else max(0, min(rpos - frag[0], frag[1] - 1 - rpos))
                weak, strong = min(ad[qpos], bd[qpos]), max(ad[qpos], bd[qpos])
                agree = 2 - (ac[qpos] == base) - (bc[qpos] == base)
                cls = pos_class.get(key, 0)
                candidates.append(
                    dict(
                        contig=contig,
                        pos=rpos,
                        ref=refb,
                        base=base,
                        cycle=cycle,
                        fdist=fdist,
                        family=family,
                        weak=weak,
                        strong=strong,
                        agree=agree,
                        cls=cls,
                        ad=ad[qpos],
                        bd=bd[qpos],
                        ac=ac[qpos],
                        bc=bc[qpos],
                        hash=name_hash,
                        strand=strand,
                        read=read_label,
                        mapq=r.mapping_quality,
                    )
                )

    if qc["spot_check_positions"] and (
        qc["spot_check_disagreements"] / qc["spot_check_positions"] > a.spot_check_max_disagree
    ):
        fail(
            f"SEQ differs from the duplex consensus (ac = bc) at {qc['spot_check_disagreements']} of "
            f"{qc['spot_check_positions']} checked bases: the per-base tags are not in SEQ's orientation "
            "(a BAM made before the fgbio tag-orientation fix?)"
        )

    # pass A: depth and base counts per position, germline flags
    counts = defaultdict(lambda: [0, 0, 0, 0])
    for b in candidates:
        counts[(b["contig"], b["pos"])][BASES.index(b["base"])] += 1
    germline = set()
    site_rows = []
    for (contig, pos), cnt in counts.items():
        refb = refseq[contig][pos]
        depth = sum(cnt)
        max_alt = max(cnt[i] for i in range(4) if BASES[i] != refb)
        if max_alt == 0:
            continue
        is_germline = max_alt >= a.germline_min_alt and max_alt > a.germline_vaf * depth
        if is_germline:
            germline.add((contig, pos))
        site_rows.append(
            (
                contig_order[contig],
                pos,
                f"{contig}\t{pos + 1}\t{refb}\t{depth}\t"
                + "\t".join(map(str, cnt))
                + f"\t{fraction6(max_alt, depth)}\t{int(is_germline)}",
            )
        )
    qc["covered_bp"] = len(counts)
    if a.dump_depth:
        with open(a.dump_depth, "w") as fh:
            for (contig, pos), cnt in sorted(counts.items(), key=lambda kv: (contig_order[kv[0][0]], kv[0][1])):
                refb = refseq[contig][pos]
                fh.write(f"{contig}\t{pos + 1}\t{sum(cnt)}\t{sum(cnt) - cnt[BASES.index(refb)]}\n")
    qc["germline_positions"] = len(germline)

    # pass B: count table, events, blocks
    n_dims = [4, len(CYCLE_BINS), len(FRAG_BINS), len(FAMILY_BINS), len(DEPTH_BINS), len(DEPTH_BINS), 3, len(classes)]
    table = defaultdict(lambda: [0, 0, 0, 0, 0])
    events = []
    blocks = defaultdict(lambda: [0, 0])
    for b in candidates:
        key = (b["contig"], b["pos"])
        if key in germline:
            qc["germline_excluded_bases"] += 1
            continue
        mismatch = b["base"] != b["ref"]
        fbin = len(FRAG_BINS) - 1 if b["fdist"] is None else bin_index(b["fdist"], CYCLE_BINS)
        cell = (
            BASES.index(b["ref"]),
            bin_index(b["cycle"], CYCLE_BINS),
            fbin,
            bin_index(b["family"], FAMILY_BINS),
            bin_index(b["weak"], DEPTH_BINS),
            bin_index(b["strong"], DEPTH_BINS),
            b["agree"],
            b["cls"],
        )
        row = table[cell]
        row[0] += 1
        blk = blocks[(b["contig"], neg_index[key] // BLOCK_SIZE)]
        blk[0] += 1
        qc["bases_counted"] += 1
        if mismatch:
            row[1 + BASES.index(b["base"])] += 1
            blk[1] += 1
            qc["mismatches"] += 1
            ctx = context(refseq[b["contig"]], b["pos"])
            line = "\t".join(
                map(
                    str,
                    [
                        b["contig"],
                        b["pos"] + 1,
                        b["ref"],
                        b["base"],
                        ctx,
                        f"{b['hash']:016x}",
                        b["strand"],
                        b["read"],
                        b["cycle"],
                        "NA" if b["fdist"] is None else b["fdist"],
                        b["family"],
                        b["ad"],
                        b["bd"],
                        b["ac"],
                        b["bc"],
                        classes[b["cls"]],
                        b["mapq"],
                    ],
                )
            )
            events.append((contig_order[b["contig"]], b["pos"], line))

    header = [
        f"#duplex-errors {VERSION}",
        "#cycle_bins\t" + ",".join(l for _, l in CYCLE_BINS),
        "#frag_end_bins\t" + ",".join(l for _, l in FRAG_BINS),
        "#family_bins\t" + ",".join(l for _, l in FAMILY_BINS),
        "#strand_depth_bins\t" + ",".join(l for _, l in DEPTH_BINS),
        "#agreement_bins\t" + ",".join(AGREEMENT),
        "#repeat_classes\t" + ",".join(classes),
    ]

    def write(suffix, columns, rows):
        with gzip.open(f"{a.out_prefix}.{suffix}.tsv.gz", "wt") as fh:
            for h in header:
                fh.write(h + "\n")
            fh.write("\t".join(columns) + "\n")
            for r in rows:
                fh.write(r + "\n")

    count_rows = []
    for cell in itertools.product(*(range(d) for d in n_dims)):
        if cell in table:
            v = table[cell]
            count_rows.append(
                "\t".join(
                    [
                        BASES[cell[0]],
                        CYCLE_BINS[cell[1]][1],
                        FRAG_BINS[cell[2]][1],
                        FAMILY_BINS[cell[3]][1],
                        DEPTH_BINS[cell[4]][1],
                        DEPTH_BINS[cell[5]][1],
                        AGREEMENT[cell[6]],
                        classes[cell[7]],
                    ]
                    + [str(x) for x in v]
                )
            )
    write(
        "counts",
        [
            "ref",
            "cycle",
            "frag_end",
            "family",
            "weak_depth",
            "strong_depth",
            "agreement",
            "repeat_class",
            "bases",
            "alt_A",
            "alt_C",
            "alt_G",
            "alt_T",
        ],
        count_rows,
    )
    write(
        "events",
        [
            "contig",
            "pos",
            "ref",
            "alt",
            "context",
            "read_hash",
            "strand",
            "read",
            "cycle",
            "frag_end_dist",
            "family",
            "ad",
            "bd",
            "ac",
            "bc",
            "repeat_class",
            "mapq",
        ],
        [line for _, _, line in sorted(events)],
    )
    write(
        "sites",
        ["contig", "pos", "ref", "depth", "A", "C", "G", "T", "alt_fraction", "germline"],
        [line for _, _, line in sorted(site_rows)],
    )

    block_rows = []
    for contig in sorted(neg, key=contig_order.get):
        positions = [pos for s, e, _ in neg[contig] for pos in range(s, e)]
        for bi in range((len(positions) + BLOCK_SIZE - 1) // BLOCK_SIZE):
            chunk = positions[bi * BLOCK_SIZE : (bi + 1) * BLOCK_SIZE]
            bases, mm = blocks.get((contig, bi), [0, 0])
            block_rows.append(f"{contig}\t{bi}\t{chunk[0]}\t{chunk[-1] + 1}\t{len(chunk)}\t{bases}\t{mm}")
    write("blocks", ["contig", "block", "start", "end", "positions", "bases", "mismatches"], block_rows)

    # depth of every position the count table covers (A/C/G/T reference, not excluded, not germline):
    # positions per (context, depth), depth 0 included, and one row per position with depth 1 or more
    hist = defaultdict(int)
    depth_rows = []
    for contig in sorted(neg, key=contig_order.get):
        s = refseq[contig]
        for start, end, _ in neg[contig]:
            for pos in range(start, end):
                key = (contig, pos)
                if s[pos] not in BASES or key in excluded or key in germline:
                    continue
                depth = sum(counts[key]) if key in counts else 0
                ctx = context(s, pos)
                hist[(ctx, depth)] += 1
                if depth > 0:
                    depth_rows.append(f"{contig}\t{pos + 1}\t{s[pos]}\t{ctx}\t{depth}")
    write("depth_hist", ["context", "depth", "positions"], [f"{c}\t{d}\t{n}" for (c, d), n in sorted(hist.items())])
    if len(neg_index) <= a.depth_positions_max:
        write("depth", ["contig", "pos", "ref", "context", "depth"], depth_rows)

    qc_keys = [
        "negative_space_bp",
        "negative_space_bp_outside_target",
        "covered_bp",
        "bases_counted",
        "mismatches",
        "germline_positions",
        "germline_excluded_bases",
        "excludelist_bases",
        "overlap_bases",
        "n_bases",
        "low_quality_bases",
        "insertions",
        "deletions",
        "reads_checked",
        "spot_check_positions",
        "spot_check_disagreements",
    ]
    qc["negative_space_bp"] = len(neg_index)
    with open(f"{a.out_prefix}.qc.tsv", "w") as fh:
        fh.write(f"#duplex-errors {VERSION}\nkey\tvalue\n")
        for k in qc_keys:
            v = neg_outside_target if k == "negative_space_bp_outside_target" else qc[k]
            fh.write(f"{k}\t{'NA' if v is None else v}\n")


if __name__ == "__main__":
    main()
