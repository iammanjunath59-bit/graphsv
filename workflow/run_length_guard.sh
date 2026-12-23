#!/bin/bash
# run_length_guard.sh
#
# Tests vg deconstruct -L followed by split_by_length.py (the length check):
#   A. nested SV panels (sweep_nested, 54 windows): does it undo the fusions?
#   B. the paper's 108 replicates (cluster_0.9 / cluster_0.95): does it keep
#      the fix for splitting?
# Minutes, not hours. Usage: bash run_length_guard.sh

set -u
source ~/miniforge3/etc/profile.d/conda.sh && conda activate pg
R=${REBUILD_DIR:-$HOME/pangenome_rebuild}
REPO=${REPO:-$HOME/graphsv}
G=$REPO/analysis/split_by_length.py
[ -s $G ] || { echo "FATAL: copy split_by_length.py into $REPO/analysis/"; exit 2; }
cd $REPO

echo "=== A. nested SV panels ==="
for L in 0.9 0.95; do
  : > $R/sweep_nested/guard_L$L.log
  for V in $R/sweep_nested/*.L$L.vcf; do
    P=${V%.L$L.vcf}
    python3 $G --clustered $V --unclustered $P.raw.vcf --out $P.L${L}g.vcf 2>> $R/sweep_nested/guard_L$L.log
  done
  echo "--- -L $L then length check:  $(awk '{for(i=1;i<=NF;i++) if($i=="split") s+=$(i+1); else if($i=="moved") m+=$(i+1)} END{print "records split", s, " samples moved", m}' $R/sweep_nested/guard_L$L.log)"
  python3 analysis/precision_recall_types.py --sweep $R/sweep_nested --vcf-suffix .L${L}g.vcf \
    --out out/nested.L${L}g > out/nested.L${L}g.stdout 2>&1
  grep -E "exact carrier set|matching a true variant" out/nested.L${L}g.summary.txt
  python3 analysis/score_groups.py --sweep $R/sweep_nested --vcf-suffix .L${L}g.vcf --out out/nested.L${L}g | grep -v "^wrote"
done

echo
echo "=== B. the paper's 108 replicates ==="
for L in 0.9 0.95; do
  for V in $R/cluster_$L/*.raw.vcf; do
    B=$(basename $V .raw.vcf)
    python3 $G --clustered $V --unclustered $R/cluster_ctrl/$B.raw.vcf \
      --out $R/cluster_$L/$B.g.vcf 2>> $R/cluster_$L/guard.log
  done
  python3 analysis/precision_recall_types.py --sweep $R/cluster_$L --vcf-suffix .g.vcf \
    --out out/cluster_${L}g > out/cluster_${L}g.stdout 2>&1
  echo "--- -L $L then length check"
  sed -n '/RECALL under/,/^$/p;/RECALL by true variant type/,/^$/p' out/cluster_${L}g.summary.txt
  grep "matching a true variant" out/cluster_${L}g.summary.txt
done
echo "COMPLETE"
