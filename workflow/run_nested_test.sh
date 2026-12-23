#!/bin/bash
# run_nested_test.sh
#
# What does vg deconstruct -L cost? Builds panels with a second, distinct SV
# inside many of the large SVs (simulate_pangenome_truth.py --nested-frac 1),
# runs PGGB exactly as in the paper, and writes four callsets per replicate:
#
#   .raw.vcf     default vg deconstruct (as PGGB writes it)
#   .wave.vcf    the paper's pipeline (vcfbub -l 0 -a 100000, vcfwave -I 1000)
#   .L0.9.vcf    vg deconstruct -L 0.9, raw, as Cactus --vcfL would make it
#   .L0.95.vcf   the same with -L 0.95
#
# Each is scored for all SVs (precision_recall_types.py) and for the groups
# (score_groups.py: kept apart, fused, companion lost).
#
# Usage:
#   bash run_nested_test.sh check     # option off reproduces the sweep; one v2 panel
#   nohup bash run_nested_test.sh run  > run_nested_test.log 2>&1 &   # 12 windows, seed 1
#   nohup bash run_nested_test.sh full > run_nested_test.log 2>&1 &   # all 54 windows
#   SEED=2 nohup bash run_nested_test.sh full > run_nested_s2.log 2>&1 &   # another seed
#
# With SEED other than 1, results go to sweep_nested_s<SEED> and out/nested_s<SEED>.*
# Each replicate also gets the length check (.L0.9g.vcf, .L0.95g.vcf) and graphsv calls.
#
# Environment: REBUILD_DIR (default ~/pangenome_rebuild), REPO (~/graphsv)

set -u
source ~/miniforge3/etc/profile.d/conda.sh && conda activate pg

MODE=${1:-check}
R=${REBUILD_DIR:-$HOME/pangenome_rebuild}
REPO=${REPO:-$HOME/graphsv}
SIM=$REPO/workflow/simulate_pangenome_truth.py
THREADS=4
SEED=${SEED:-1}
OUT=sweep_nested; TAG=nested
[ "$SEED" != 1 ] && { OUT=sweep_nested_s$SEED; TAG=nested_s$SEED; }
cd "$R" || { echo "FATAL: no $R"; exit 2; }
mkdir -p $OUT

for t in pggb vg vcfbub vcfwave bgzip samtools python3; do
  command -v "$t" >/dev/null || { echo "FATAL: $t not on PATH"; exit 2; }
done
grep -q -- "--nested-frac" "$SIM" || { echo "FATAL: $SIM is the old simulator; copy in the new one"; exit 2; }
[ -s "$REPO/analysis/score_groups.py" ] || { echo "FATAL: copy score_groups.py into $REPO/analysis/"; exit 2; }
[ -s "$REPO/analysis/split_by_length.py" ] || { echo "FATAL: copy split_by_length.py into $REPO/analysis/"; exit 2; }

sim () {  # sim <window> <seed> <prefix> [extra options]
  local W=$1 SEED=$2 P=$3; shift 3
  python3 "$SIM" --backbone "data/windows/${W}.fa" --sv-bed "data/windows/${W}_svs.bed" \
    --window-start "${W#chr20_}" --n-hap 20 --seed "$SEED" --ne 20000 \
    --mode stratified --out-prefix "$P" "$@" > "${P}.sim.log" 2>&1
}

decon () {  # decon <gfa> <out.vcf> [extra options]; the command PGGB runs for -V anc:#
  local gfa=$1 out=$2; shift 2
  vg deconstruct -P anc -H '#' -e -a -t $THREADS "$@" "$gfa" > "$out" 2> "${out%.vcf}.vg.log"
}

if [ "$MODE" = "check" ]; then
  W=chr20_10000000; mkdir -p nested_check
  sim $W 1 nested_check/off
  ok=1
  for f in truth_svs.tsv truth_snps.tsv haplotypes.fa; do
    if cmp -s "nested_check/off.$f" "sweep54d/${W}_s1.$f"; then echo "option off, $f: IDENTICAL to the sweep"
    else echo "option off, $f: DIFFERS from the sweep"; ok=0; fi
  done
  sim $W 1 nested_check/on --nested-frac 1.0
  echo "option on: $(grep -c . nested_check/on.truth_groups.tsv) lines in the groups table (header included)"
  cut -f3,4 nested_check/on.truth_groups.tsv | sort | uniq -c
  [ $ok = 1 ] && echo "CHECK PASSED. Start: nohup bash $REPO/workflow/run_nested_test.sh run > ~/run_nested_test.log 2>&1 &" \
              || echo "CHECK FAILED: paste this output before running anything else"
  exit 0
fi

ALL="chr20_10000000 chr20_14000000 chr20_39000000 chr20_2000000 chr20_35000000
     chr20_22000000 chr20_3000000 chr20_34000000 chr20_48000000
     chr20_50000000 chr20_23000000 chr20_25000000"
if [ "$MODE" = "full" ]; then WINDOWS=$(awk 'NR>1{print $1"_"$2}' data/eligible_windows.tsv)
else WINDOWS="$ALL"; fi

echo "start $(date '+%F %T')  mode $MODE  seed $SEED  into $OUT"
mkdir -p "$REPO/out/gsv_$TAG"
for W in $WINDOWS; do
  P=$OUT/${W}_s$SEED
  [ -s "${P}.L0.95.vcf" ] && { echo "skip $W"; continue; }
  sim $W $SEED "$P" --nested-frac 1.0
  [ -s "${P}.truth_groups.tsv" ] || { echo "SIMULATION FAILED $W, see ${P}.sim.log"; continue; }
  bgzip -@$THREADS -k -f "${P}.haplotypes.fa"
  samtools faidx "${P}.haplotypes.fa.gz"
  rm -rf "${P}_pggb"; mkdir -p "${P}_pggb"
  pggb -i "${P}.haplotypes.fa.gz" -o "${P}_pggb" \
       -n 21 -t $THREADS -p 95 -s 5000 -V anc:# > "${P}.pggb.log" 2>&1
  GFA=$(ls ${P}_pggb/*.smooth.final.gfa 2>/dev/null | head -1)
  VCF=$(ls ${P}_pggb/*.smooth.final.anc.vcf 2>/dev/null | head -1)
  if [ -z "$GFA" ] || [ -z "$VCF" ]; then echo "PGGB FAILED $W"; continue; fi
  cp "$GFA" "${P}.final.gfa"; cp "$VCF" "${P}.raw.vcf"
  vcfbub -l 0 -a 100000 -i "${P}.raw.vcf" 2>/dev/null > "${P}.bub.vcf"
  vcfwave -I 1000 "${P}.bub.vcf" > "${P}.wave.vcf" 2>/dev/null
  decon "${P}.final.gfa" "${P}.L0.9.vcf" -L 0.9
  decon "${P}.final.gfa" "${P}.L0.95.vcf" -L 0.95
  for L in 0.9 0.95; do
    python3 "$REPO/analysis/split_by_length.py" --clustered "${P}.L$L.vcf" --unclustered "${P}.raw.vcf" \
      --out "${P}.L${L}g.vcf" 2>> "$OUT/guard.log"
  done
  ( cd "$REPO" && python3 src/graphsv.py --gfa "$R/${P}.final.gfa" --ref-prefix anc --carriers \
      --out "out/gsv_$TAG/$(basename $P).gsv.tsv" 2>> "out/gsv_$TAG/run.log" ) || echo "graphsv FAILED $W"
  rm -rf "${P}_pggb" "${P}.haplotypes.fa.gz" "${P}.haplotypes.fa.gz".* "${P}.bub.vcf"
  echo "$(date +%H:%M) done $W   groups $(($(wc -l < ${P}.truth_groups.tsv) - 1))"
done

echo
echo "=== scoring ==="
mkdir -p "$REPO/out"
for S in .raw.vcf .wave.vcf .L0.9.vcf .L0.95.vcf .L0.9g.vcf .L0.95g.vcf; do
  n=$TAG${S%.vcf}
  python3 "$REPO/analysis/precision_recall_types.py" --sweep "$R/$OUT" --vcf-suffix $S \
    --out "$REPO/out/$n" > "$REPO/out/$n.stdout" 2>&1
  echo
  echo "##### $S"
  grep -E "exact carrier set|matching a true variant" "$REPO/out/$n.summary.txt"
  python3 "$REPO/analysis/score_groups.py" --sweep "$R/$OUT" --vcf-suffix $S --out "$REPO/out/$n" | grep -v "^wrote"
done
echo
echo "##### graphsv --carriers"
( cd "$REPO" && python3 analysis/score_graphsv.py --truth-dir "$R/$OUT" --calls-dir "out/gsv_$TAG" --out "out/gsv_$TAG" | head -4 )
echo
echo "COMPLETE $(date '+%F %T')"
