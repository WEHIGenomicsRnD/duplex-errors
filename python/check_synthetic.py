#!/usr/bin/env python3
"""
Check scanner (or oracle) output for the synthetic BAM against the known answers in expectations.json.

Usage: check_synthetic.py <expectations.json> <out_prefix>
"""

import csv
import gzip
import json
import sys


def read_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def fnv1a64(data):
    h = 0xCBF29CE484222325
    for b in data:
        h ^= b
        h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return f"{h:016x}"


def main():
    expect = json.load(open(sys.argv[1]))
    prefix = sys.argv[2]
    events = read_tsv(f"{prefix}.events.tsv.gz")
    sites = read_tsv(f"{prefix}.sites.tsv.gz")
    counts = read_tsv(f"{prefix}.counts.tsv.gz")
    blocks = read_tsv(f"{prefix}.blocks.tsv.gz")
    hist = read_tsv(f"{prefix}.depth_hist.tsv.gz")
    depth = read_tsv(f"{prefix}.depth.tsv.gz")
    qc = {r["key"]: r["value"] for r in read_tsv(f"{prefix}.qc.tsv")}
    errors = []

    def check(ok, msg):
        if not ok:
            errors.append(msg)

    by_pos = {}
    for e in events:
        by_pos.setdefault((e["contig"], int(e["pos"])), []).append(e)

    for x in expect["events"]:
        found = [e for e in by_pos.get((x["contig"], x["pos"]), []) if e["read_hash"] == fnv1a64(x["name"].encode())]
        check(len(found) == 1, f"{x['name']}: expected one event at {x['contig']}:{x['pos']}, found {len(found)}")
        if len(found) != 1:
            continue
        e = found[0]
        agree = 2 - (e["ac"] == e["alt"]) - (e["bc"] == e["alt"])
        got = dict(e, agreement=["both_agree", "one_disagrees", "both_disagree"][agree])
        for k, v in x.items():
            if k in ("contig", "pos", "name"):
                continue
            check(str(got[k]) == str(v), f"{x['name']}: {k} is {got[k]}, expected {v}")

    for x in expect["absent"]:
        check((x["contig"], x["pos"]) not in by_pos, f"{x['name']}: unexpected event at {x['contig']}:{x['pos']}")

    g = expect["germline_site"]
    site = [s for s in sites if (s["contig"], int(s["pos"])) == (g["contig"], g["pos"])]
    check(len(site) == 1 and site[0]["germline"] == "1", f"germline site {g} not flagged: {site}")
    check((g["contig"], g["pos"]) not in by_pos, "events at the germline site")
    rsite = expect["recurrent_site"]
    site = [s for s in sites if (s["contig"], int(s["pos"])) == (rsite["contig"], rsite["pos"])]
    check(
        len(site) == 1 and site[0]["germline"] == "0" and int(site[0][rsite["alt"]]) == 2,
        f"recurrent site {rsite}: {site}",
    )
    check(len(by_pos.get((rsite["contig"], rsite["pos"]), [])) == 2, "recurrent site: expected 2 events")

    for k, v in expect["qc"].items():
        check(qc.get(k) == str(v), f"qc {k} is {qc.get(k)}, expected {v}")

    # the three summaries of the same bases agree with each other
    n_bases = sum(int(r["bases"]) for r in counts)
    n_mm = sum(int(r[f"alt_{b}"]) for r in counts for b in "ACGT")
    check(n_bases == int(qc["bases_counted"]), "count table bases != qc bases_counted")
    check(n_mm == int(qc["mismatches"]) == len(events), "count table mismatches != qc mismatches != events")
    check(sum(int(b["bases"]) for b in blocks) == n_bases, "block bases != count table bases")
    check(sum(int(b["mismatches"]) for b in blocks) == n_mm, "block mismatches != count table mismatches")
    check(sum(int(b["positions"]) for b in blocks) == int(qc["negative_space_bp"]), "block positions != negative bp")

    # the depth histogram and the per-position depth cover the same bases as the count table
    check(sum(int(h["depth"]) * int(h["positions"]) for h in hist) == n_bases, "depth histogram bases != bases")
    check(sum(int(d["depth"]) for d in depth) == n_bases, "per-position depth bases != bases")
    check(
        sum(int(h["positions"]) for h in hist if h["depth"] != "0") == len(depth),
        "covered positions of the depth histogram != per-position depth rows",
    )
    check(all(d["context"][1] == d["ref"] for d in depth), "per-position depth: context not centred on ref")
    depth_pos = {(d["contig"], int(d["pos"])) for d in depth}
    g, ex = expect["germline_site"], expect["excluded_positions"]
    check((g["contig"], g["pos"]) not in depth_pos, "per-position depth has the germline site")
    check(not any((c, p) in depth_pos for c, p in ex), "per-position depth has excluded positions")
    check(("chr2", 1001) not in depth_pos, "per-position depth has the N reference position")
    check(any(h["context"].endswith("N") for h in hist), "no context with an N at the contig end")
    check(any(h["context"].startswith("N") for h in hist), "no context with an N next to the N reference base")

    if errors:
        print("\n".join(errors))
        sys.exit(1)
    print(f"ok: {len(expect['events'])} planted events, {len(events)} events, {n_bases} bases")


if __name__ == "__main__":
    main()
