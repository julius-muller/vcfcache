#!/bin/bash
# CPU calibration on ITCCdev (AMD EPYC Rome; ITCCprod runs Intel Broadwell): the full stack of the
# 40-genome campaign (cohort40.sh, unchanged) for 6 of its genomes, spanning the miss rates
# (KPGP-00086 and -00128, whose direct outputs must also equal ITCCprod's; LP6005442-DNA_B03 5.3%,
# LP6005443-DNA_A07 7.2%, LP6005677-DNA_G01 11%, LP6005592-DNA_C05 21% misses against the 1% blueprint).
# First dev_node_setup.sh on every worker, then one job per annotator and genome, as on ITCCprod.
# SETUP=0 skips the node setup (done already).
# Usage (on dev-sl-head, from the cost_model folder): [SETUP=0] dev_calib_submit.sh <deployment> [annotators]
set -uo pipefail
DEP=$1; ANS=${2:-"fastvep veprs vep116 snpeff"}
L=/results/cohort40/logs
GEN="LP6005592-DNA_C05 LP6005677-DNA_G01 LP6005443-DNA_A07 LP6005442-DNA_B03 KPGP-00086 KPGP-00128"
sb() { sbatch --parsable -p benchmark --exclusive --export=ALL,STACK=full "$@"; }
ids=""; [ "${SETUP:-1}" = 0 ] || \
for n in $(sinfo -p benchmark -h -N -o %N | sort -u); do
  id=$(sb -t 2:00:00 -w $n -J devsetup-$n -o $L/devsetup-$n-%j.out dev_node_setup.sh) || exit 1; ids="$ids:$id"
done
echo "setup jobs: $ids"
declare -A LIM=([fastvep]=4:00:00 [veprs]=5:00:00 [vep116]=12:00:00 [snpeff]=8:00:00)
for s in $GEN; do for an in $ANS; do
  id=$(sb -t ${LIM[$an]} ${ids:+--dependency=afterok$ids} -J calib-$an-$s -o $L/measure-$an-$s-%j.out cohort40.sh $DEP $an measure $s) || exit 1
  echo -e "$an\t$s\t$id"
done; done | tee -a /mnt/data/slurm-results/cohort40/jobs_calib.tsv
