#!/bin/bash
# Scaling of cached and direct annotation with cores and memory (ITCCdev; cohort40.sh measure with
# CORES and SCALE, full stack). One genome (KPGP-00128, 4.6 M variants); arms: direct, gnomAD AF >= 1%
# cache (fastVEP also with 1 kb miss sources) and rerun. Every process of a run is confined to the first
# n cores and the annotator gets n threads (fastVEP) or forks (VEP, vep-rs); SnpEff has no thread
# setting (one process per stage). Memory: Slurm --mem on an exclusive node (cgroup limit, page cache
# included). Cores: fastVEP and vep-rs 1-16, VEP 4-16 (at 1-2 cores a direct genome exceeds the 12 h
# job limit), SnpEff 2-16; memory 8 and 16 GB at 16 cores (not SnpEff, whose stages need ~28 GB).
# Tags: c<n> (all memory) and c16_m<gb>, with _r<REP> for repeats. CORESET and MEMS override the core
# counts and memory limits (empty MEMS: none).
# Usage (on dev-sl-head, from the cost_model folder): [REP=n] [CORESET=..] [MEMS=..] scale_submit.sh <deployment> [sample] [annotators]
set -uo pipefail
DEP=$1; S=${2:-KPGP-00128}; ANS=${3:-"fastvep veprs vep116 snpeff"}
L=/results/cohort40/logs; mkdir -p /mnt/data/slurm-results/scale
for an in $ANS; do
  case $an in
  fastvep) CS="1 2 4 8 16"; MS="8 16"; AR="af001 af001_n10 rerun";;
  veprs) CS="1 2 4 8 16"; MS="8 16"; AR="af001 rerun";;
  vep116) CS="4 8 16"; MS="8 16"; AR="af001 rerun";;
  snpeff) CS="2 4 8 16"; MS=""; AR="af001 rerun";;
  esac
  CS=${CORESET-$CS}; MS=${MEMS-$MS}
  run() {  # tag cores [mem GB]
    local m=${3:+--mem=${3}G}; set -- $1${REP:+_r$REP} $2 ${3:-}
    id=$(STACK=full CORES=$2 SCALE=$1 SCALE_ARMS="$AR" sbatch --parsable -p benchmark --exclusive $m -t 12:00:00 --export=ALL \
      -J scale-$an-$1 -o $L/scale-$an-$1-$S-%j.out cohort40.sh $DEP $an measure $S) || exit 1
    echo -e "$an\t$1\t$S\t$id"
  }
  for c in $CS; do run c$c $c; done
  for m in $MS; do run c16_m$m 16 $m; done
done | tee -a /mnt/data/slurm-results/scale/jobs.tsv
