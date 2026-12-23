#!/usr/bin/env python3
"""
score_groups.py

Scores the v2 companion SVs (simulate_pangenome_truth.py --nested-frac) in a
callset. Each group is a primary SV and a distinct companion SV inside it,
carried by disjoint haplotypes. For every group it asks:

  primary exact     a type and size matched allele has exactly the primary's
                    carriers (the same test as precision_recall_types.py)
  companion exact   the same for the companion
  both exact        the two events kept apart, each with the right carriers
  fused             one allele overlapping the primary carries exactly the
                    union of both carrier sets: two events merged into one
  companion absent  no allele overlapping the companion is carried by any of
                    its carriers: the companion has vanished, for example
                    into the reference allele

Usage:
  python3 score_groups.py --sweep DIR --vcf-suffix .raw.vcf --out out/name

DIR holds <rep>.truth_svs.tsv, <rep>.truth_groups.tsv and <rep><suffix>.
Writes <out>.groups.tsv (one row per group) and prints a summary by relation.
"""

import argparse
import csv
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for d in (HERE, os.path.join(HERE, "..", "analysis"),
          os.path.expanduser("~/graphsv/analysis")):
    if os.path.exists(os.path.join(d, "precision_recall_types.py")):
        sys.path.insert(0, d)
        break
import precision_recall_types as prt  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", required=True)
    ap.add_argument("--vcf-suffix", default=".raw.vcf")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-size", type=int, default=50)
    args = ap.parse_args()

    rows_out = []
    for gpath in sorted(glob.glob(os.path.join(args.sweep, "*.truth_groups.tsv"))):
        base = gpath[: -len(".truth_groups.tsv")]
        rep = os.path.basename(base)
        tpath, vpath = base + ".truth_svs.tsv", base + args.vcf_suffix
        if not (os.path.exists(tpath) and os.path.exists(vpath)):
            print(f"skip {rep}: missing truth or {args.vcf_suffix}", file=sys.stderr)
            continue
        truth = {t["sv_id"]: t for t in prt.read_truth(tpath)}
        alts, samples = prt.read_vcf(vpath, args.min_size)
        name_to_idx = {}
        for si, s in enumerate(samples):
            digits = "".join(ch for ch in s.split("#")[0] if ch.isdigit())
            if digits:
                name_to_idx[int(digits)] = si
        exact = {r["sv_id"]: r["carrier_exact"]
                 for r in prt.score(list(truth.values()), alts, name_to_idx,
                                    0.20, 50, 200)}
        for g in csv.DictReader(open(gpath), delimiter="\t"):
            p, c = truth[g["primary_id"]], truth[g["companion_id"]]
            pc = {name_to_idx[i] for i in p["carriers"] if i in name_to_idx}
            cc = {name_to_idx[i] for i in c["carriers"] if i in name_to_idx}
            ptol = max(200, p["len"] // 2)
            over_p = [a for a in alts
                      if a["end"] > p["start"] - ptol and a["pos"] < p["end"] + ptol]
            over_c = [a for a in alts
                      if a["end"] > c["start"] - 200 and a["pos"] < c["end"] + 200]
            fused = int(any(a["carriers"] == (pc | cc) for a in over_p))
            absent = int(not any(a["carriers"] & cc for a in over_c))
            pe, ce = exact.get(p["sv_id"], 0), exact.get(c["sv_id"], 0)
            rows_out.append({
                "replicate": rep, "relation": g["relation"], "frac": g["frac"],
                "primary_id": p["sv_id"], "companion_id": c["sv_id"],
                "primary_len": p["len"], "companion_len": c["len"],
                "primary_exact": pe, "companion_exact": ce,
                "both_exact": int(pe and ce), "fused": fused,
                "companion_absent": absent,
            })

    if not rows_out:
        sys.exit("no groups scored: are there *.truth_groups.tsv files in the sweep?")
    cols = list(rows_out[0].keys())
    with open(args.out + ".groups.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows_out:
            fh.write("\t".join(str(r[k]) for k in cols) + "\n")

    def key(r):
        f = r["frac"]
        f = "" if f in ("", "nan") or (isinstance(f, float) and math.isnan(f)) else f
        return (r["relation"], f)

    print(f"groups scored: {len(rows_out)}   callset suffix: {args.vcf_suffix}")
    print(f"{'relation':14}{'frac':>6}{'n':>5}{'primary':>9}{'companion':>11}"
          f"{'both':>7}{'fused':>7}{'absent':>8}")
    for k in sorted({key(r) for r in rows_out}) + [("ALL", "")]:
        s = rows_out if k[0] == "ALL" else [r for r in rows_out if key(r) == k]
        n = len(s)

        def f(x):
            return f"{sum(r[x] for r in s) / n:.3f}"
        print(f"{k[0]:14}{k[1]:>6}{n:>5}{f('primary_exact'):>9}"
              f"{f('companion_exact'):>11}{f('both_exact'):>7}{f('fused'):>7}"
              f"{f('companion_absent'):>8}")
    print(f"\nwrote {args.out}.groups.tsv")


if __name__ == "__main__":
    main()
