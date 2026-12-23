#!/bin/bash
# run_nested_extra.sh
#
# Adds the paper's two remedies to the nested SV test (run_nested_test.sh):
#   the VCF join (vcf_partition_merge.py, 21-mer 0.8, on the .wave.vcf), and
#   graphsv --carriers on the saved graphs.
# Both are scored as in the paper; the groups are tabulated by relation.
# Takes a few minutes. Usage: bash run_nested_extra.sh

set -u
source ~/miniforge3/etc/profile.d/conda.sh && conda activate pg
R=${REBUILD_DIR:-$HOME/pangenome_rebuild}
REPO=${REPO:-$HOME/graphsv}
S=$R/sweep_nested
cd "$REPO" || exit 2
[ -s analysis/vcf_partition_merge.py ] || { echo "FATAL: no analysis/vcf_partition_merge.py"; exit 2; }

echo "=== VCF join on the paper pipeline callsets ==="
for V in $S/*.wave.vcf; do
  P=${V%.wave.vcf}
  [ -s $P.join.vcf ] || python3 analysis/vcf_partition_merge.py --vcf $V --out $P.join.vcf > /dev/null 2>> $S/join.log
done
python3 analysis/precision_recall_types.py --sweep $S --vcf-suffix .join.vcf --out out/nested.join > out/nested.join.stdout 2>&1
grep -E "exact carrier set|matching a true variant" out/nested.join.summary.txt
python3 analysis/score_groups.py --sweep $S --vcf-suffix .join.vcf --out out/nested.join | grep -v "^wrote"

echo
echo "=== graphsv --carriers on the saved graphs ==="
mkdir -p out/gsv_nested
for G in $S/*.final.gfa; do
  B=$(basename $G .final.gfa)
  [ -s out/gsv_nested/$B.gsv.tsv ] || python3 src/graphsv.py --gfa $G --ref-prefix anc --carriers \
      --out out/gsv_nested/$B.gsv.tsv 2>> out/gsv_nested/run.log || echo "FAILED $B"
done
python3 analysis/score_graphsv.py --truth-dir $S --calls-dir out/gsv_nested --out out/gsv_nested | head -4
python3 - $S out/gsv_nested.perSV.tsv <<'EOF'
import csv, glob, os, sys
sweep, persv = sys.argv[1], sys.argv[2]
car = {(r["replicate"], r["sv_id"]): int(r["carrier"])
       for r in csv.DictReader(open(persv), delimiter="\t")}
rows = []
for g in glob.glob(os.path.join(sweep, "*.truth_groups.tsv")):
    rep = os.path.basename(g)[: -len(".truth_groups.tsv")]
    for r in csv.DictReader(open(g), delimiter="\t"):
        p = car.get((rep, r["primary_id"])); c = car.get((rep, r["companion_id"]))
        if p is None or c is None:
            continue
        f = "" if r["frac"] == "nan" else r["frac"]
        rows.append((r["relation"], f, p, c))
print("graphsv groups (fusion is not scored for graphsv calls)")
print(f"{'relation':14}{'frac':>6}{'n':>5}{'primary':>9}{'companion':>11}{'both':>7}")
keys = sorted({(a, b) for a, b, _, _ in rows}) + [("ALL", "")]
for k in keys:
    s = rows if k[0] == "ALL" else [x for x in rows if (x[0], x[1]) == k]
    n = len(s)
    print(f"{k[0]:14}{k[1]:>6}{n:>5}{sum(x[2] for x in s)/n:>9.3f}"
          f"{sum(x[3] for x in s)/n:>11.3f}{sum(x[2] and x[3] for x in s)/n:>7.3f}")
EOF
echo "COMPLETE"
