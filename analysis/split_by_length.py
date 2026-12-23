#!/usr/bin/env python3
"""
split_by_length.py

A length check for VCFs made with vg deconstruct -L (allele clustering).

-L merges traversals whose graph positions mostly overlap. That rejoins one
SV split by point mutations, but it also fuses two distinct SVs whose lengths
differ by a few percent. vg records, per sample, the length difference
between the sample's own traversal and the allele it was merged into
(FORMAT/TL). This script uses TL to undo the fusions and keep the rest:

  for each record and each allele (the reference allele included), the
  samples genotyped as that allele are grouped by TL; groups more than
  max(--min-bp, --min-frac x allele length change) apart are distinct events.
  The group nearest TL 0 keeps the allele. Every other group gets an allele
  of its own, whose sequence is taken from the unclustered VCF of the same
  graph (vg deconstruct without -L): same POS and REF, the allele carried by
  most of the group's samples there.

Pieces of one event split by point mutations have TL 0 and stay merged.

Limitation: TL is one value per sample. For a sample with two different
called alleles, which allele it refers to is ambiguous; such samples are left
unchanged and counted in the report. Haploid samples (as in the simulations)
are never ambiguous.

Usage:
  python3 split_by_length.py --clustered X.L0.95.vcf --unclustered X.raw.vcf \
      --out X.L0.95g.vcf [--min-bp 50] [--min-frac 0.02]
"""

import argparse
import sys
from collections import Counter


def read_unclustered(path):
    """(pos, ref) -> (alts, genotype allele lists per sample)"""
    recs = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            alts = f[4].split(",")
            gts = [g.split(":")[0].replace("/", "|").split("|") for g in f[9:]]
            recs[(f[1], f[3])] = (alts, gts)
    return recs


def groups_by_gap(items, gap):
    """items: list of (tl, sample index), sorted by tl; split where consecutive
    TL values differ by more than gap."""
    items = sorted(items)
    out, cur = [], [items[0]]
    for prev, it in zip(items, items[1:]):
        if it[0] - prev[0] > gap:
            out.append(cur)
            cur = []
        cur.append(it)
    out.append(cur)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clustered", required=True)
    ap.add_argument("--unclustered", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-bp", type=int, default=50)
    ap.add_argument("--min-frac", type=float, default=0.02)
    a = ap.parse_args()

    unc = read_unclustered(a.unclustered)
    n_rec = n_split = n_new = n_moved = n_ambig = n_nomatch = 0
    with open(a.clustered) as fh, open(a.out, "w") as out:
        for line in fh:
            if line.startswith("#"):
                out.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            n_rec += 1
            fmt = f[8].split(":")
            if "TL" not in fmt:
                out.write(line)
                continue
            itl, igt = fmt.index("TL"), fmt.index("GT")
            alts = f[4].split(",")
            samples = [s.split(":") for s in f[9:]]
            calls = [s[igt].replace("/", "|").split("|") for s in samples]
            by_allele = {}
            for si, (s, c) in enumerate(zip(samples, calls)):
                called = {x for x in c if x not in (".", "")}
                if len(called) != 1:
                    if len(called) > 1:
                        n_ambig += 1
                    continue
                tl = s[itl] if itl < len(s) else "."
                if tl in (".", ""):
                    continue
                by_allele.setdefault(called.pop(), []).append((int(tl), si))
            new_alts, changed = list(alts), False
            for allele, items in by_allele.items():
                k = int(allele)
                seq = f[3] if k == 0 else alts[k - 1]
                size = abs(len(seq) - len(f[3])) if k else max(
                    (abs(len(x) - len(f[3])) for x in alts), default=0)
                gap = max(a.min_bp, a.min_frac * size)
                grp = groups_by_gap(items, gap)
                if len(grp) == 1:
                    continue
                keep = min(grp, key=lambda g: min(abs(t) for t, _ in g))
                u = unc.get((f[1], f[3]))
                for g in grp:
                    if g is keep:
                        continue
                    if u is None:
                        n_nomatch += 1
                        continue
                    ualts, ugts = u
                    votes = Counter(x for _, si in g for x in ugts[si]
                                    if x not in (".", "0", ""))
                    if not votes:
                        n_nomatch += 1
                        continue
                    useq = ualts[int(votes.most_common(1)[0][0]) - 1]
                    if useq in new_alts:
                        idx = new_alts.index(useq) + 1
                    else:
                        new_alts.append(useq)
                        idx = len(new_alts)
                        n_new += 1
                    for _, si in g:
                        c = calls[si]
                        sep = "|" if "|" in samples[si][igt] else "/"
                        samples[si][igt] = sep.join(str(idx) if x == allele else x for x in c)
                        samples[si][itl] = "0"
                        n_moved += 1
                    changed = True
            if changed:
                n_split += 1
                f[4] = ",".join(new_alts)
                f[9:] = [":".join(s) for s in samples]
            out.write("\t".join(f) + "\n")
    print(f"records {n_rec}  split {n_split}  new alleles {n_new}  samples moved {n_moved}  "
          f"ambiguous samples left {n_ambig}  groups without a match {n_nomatch}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
