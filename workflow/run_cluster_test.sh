#!/bin/bash
# run_cluster_test.sh
#
# Does vg deconstruct's own allele clustering (-L/--cluster) undo the
# splitting described in the BMC Genomics paper?
#
# For each saved PGGB graph of the chromosome 20 sweep, the script runs
# vg deconstruct again, once without -L (control) and once for each -L
# threshold, then applies the same vcfbub and vcfwave steps as the paper
# (vcfbub -l 0 -a 100000, vcfwave -I 1000). Each setting gets its own sweep
# directory, which precision_recall_types.py then scores against the truth.
#
# The control must reproduce the paper's callsets. If its raw VCFs are not
# identical to the saved ones, the deconstruct command differs from the one
# PGGB ran, the comparison is not like for like, and the script says so.
#
# Usage:
#   bash run_cluster_test.sh check     # vg version, -L help text, one replicate
#   nohup bash run_cluster_test.sh run > run_cluster_test.log 2>&1 &
#
# Environment: REBUILD_DIR (default ~/pangenome_rebuild), REPO (~/graphsv),
#              LS (thresholds, default "0.9 0.95 0.99")

set -u
source ~/miniforge3/etc/profile.d/conda.sh && conda activate pg

MODE=${1:-check}
R=${REBUILD_DIR:-$HOME/pangenome_rebuild}
REPO=${REPO:-$HOME/graphsv}
LS=${LS:-"0.9 0.95 0.99"}
THREADS=4
cd "$R" || { echo "FATAL: no $R"; exit 2; }

for t in vg vcfbub vcfwave python3; do
  command -v "$t" >/dev/null || { echo "FATAL: $t not on PATH"; exit 2; }
done

echo "vg: $(vg version 2>&1 | head -1)"
echo "deconstruct options mentioning clustering:"
vg deconstruct --help 2>&1 | grep -i -E -A2 "cluster" || echo "  NONE FOUND: this vg has no -L option"

# the same command PGGB runs for -V anc:#, with extra options appended
decon () {  # decon <gfa> <out.vcf> [extra options]
  local gfa=$1 out=$2; shift 2
  vg deconstruct -P anc -H '#' -e -a -t $THREADS "$@" "$gfa" > "$out" 2> "${out%.vcf}.vg.log"
}

post () {  # post <prefix>: raw -> bub -> wave, as in the paper
  vcfbub -l 0 -a 100000 -i "$1.raw.vcf" 2>/dev/null > "$1.bub.vcf"
  vcfwave -I 1000 "$1.bub.vcf" > "$1.wave.vcf" 2>/dev/null
}

body_md5 () { grep -v '^#' "$1" | md5sum | cut -c1-12; }

REPS=$(ls sweep54d/*.final.gfa 2>/dev/null | sed 's#sweep54d/##; s#\.final\.gfa##')
NREP=$(echo "$REPS" | grep -c .)
echo "saved graphs found: $NREP (expected 108)"
[ "$NREP" -gt 0 ] || { echo "FATAL: no sweep54d/*.final.gfa"; exit 2; }

if [ "$MODE" = "check" ]; then
  REP=$(echo "$REPS" | head -1)
  mkdir -p cluster_check
  P=cluster_check/$REP
  decon "sweep54d/$REP.final.gfa" "$P.ctrl.raw.vcf"
  if [ "$(body_md5 $P.ctrl.raw.vcf)" = "$(body_md5 sweep54d/$REP.raw.vcf)" ]; then
    echo "control for $REP: IDENTICAL to the saved raw VCF (command matches PGGB)"
  else
    echo "control for $REP: DIFFERS from the saved raw VCF"
    echo "  records: control $(grep -vc '^#' $P.ctrl.raw.vcf)   saved $(grep -vc '^#' sweep54d/$REP.raw.vcf)"
    echo "  see $P.ctrl.raw.vg.log; paste this output before running the full test"
  fi
  for L in $LS; do
    decon "sweep54d/$REP.final.gfa" "$P.L$L.raw.vcf" -L "$L"
    echo "  -L $L: records $(grep -vc '^#' $P.L$L.raw.vcf)   (vg messages in $P.L$L.raw.vg.log)"
  done
  echo "CHECK DONE. If the control is identical and -L ran, start: nohup bash run_cluster_test.sh run > run_cluster_test.log 2>&1 &"
  exit 0
fi

echo "start $(date '+%F %T')   thresholds: control $LS"
for S in ctrl $LS; do
  D=cluster_$S; mkdir -p "$D"
  n_same=0; n_diff=0
  for REP in $REPS; do
    P=$D/$REP
    [ -s "$P.wave.vcf" ] && continue
    ln -sf "$R/sweep54d/$REP.truth_svs.tsv" "$D/"
    if [ "$S" = "ctrl" ]; then
      decon "sweep54d/$REP.final.gfa" "$P.raw.vcf"
      if [ "$(body_md5 $P.raw.vcf)" = "$(body_md5 sweep54d/$REP.raw.vcf)" ]; then
        n_same=$((n_same+1)); else n_diff=$((n_diff+1)); fi
    else
      decon "sweep54d/$REP.final.gfa" "$P.raw.vcf" -L "$S"
    fi
    post "$P"
    rm -f "$P.bub.vcf"
  done
  [ "$S" = "ctrl" ] && echo "control raw VCFs identical to saved: $n_same   different: $n_diff"
  echo "$(date +%H:%M) built $D"
done

echo
echo "=== scoring (same scorer and criteria as the paper) ==="
mkdir -p "$REPO/out"
for S in ctrl $LS; do
  python3 "$REPO/analysis/precision_recall_types.py" --sweep "$R/cluster_$S" \
    --vcf-suffix .wave.vcf --out "$REPO/out/cluster_$S" > "$REPO/out/cluster_$S.stdout" 2>&1
done

echo
printf "%-8s %10s %10s %10s %10s %10s\n" setting carriers DUP DEL DUP_30kb precision
for S in ctrl $LS; do
  f="$REPO/out/cluster_$S.summary.txt"
  [ -s "$f" ] || { echo "$S: no summary, see $REPO/out/cluster_$S.stdout"; continue; }
  all=$(grep "exact carrier set" "$f" | awk '{print $NF}')
  dup=$(awk '/RECALL by true variant type/{t=1;next} t&&$1=="DUP"{print $NF;exit}' "$f")
  del=$(awk '/RECALL by true variant type/{t=1;next} t&&$1=="DEL"{print $NF;exit}' "$f")
  prec=$(grep "matching a true variant of compatible type and size" "$f" | awk '{print $NF}')
  d30=$(python3 - "$REPO/out/cluster_$S.perSV.tsv" <<'EOF'
import csv, sys
k = n = 0
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["type"] == "DUP" and str(r["size_bin"]) == "30000":
        n += 1; k += int(r["carrier_exact"])
print(f"{k}/{n}")
EOF
)
  printf "%-8s %10s %10s %10s %10s %10s\n" "$S" "$all" "$dup" "$del" "$d30" "$prec"
done
echo
echo "Paper, release style VCF: carriers 0.8623, DUP at 30 kb 20/189, precision 0.9991."
echo "The control row should match these; full reports are in $REPO/out/cluster_*.summary.txt"
echo "COMPLETE $(date '+%F %T')"
