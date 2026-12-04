#!/bin/bash
# Runs on the ITCCprod head node as ubuntu, with the SSH agent forwarded (ssh -A): the head node's own
# key is not authorised on ITCCdev, and rsync runs as root (sudo --preserve-env=SSH_AUTH_SOCK) to read
# appuser's files.
# Stage the full-stack calibration inputs from ITCCprod to ITCCdev (dev-sl-head), rate-limited so that
# the production benchmarks reading /results are not slowed. Resumable (rsync).
set -uo pipefail
DEV=ubuntu@10.133.255.21
E="ssh -o UserKnownHostsFile=/home/ubuntu/.ssh/known_hosts -o BatchMode=yes"
R="sudo -n --preserve-env=SSH_AUTH_SOCK rsync -rlptDR --bwlimit=60000 -e \"$E\" --rsync-path=\"sudo -n -u appuser rsync\""
log() { echo "[$(date -Is)] $*"; }
S=/mnt/data/slurm-results
sync() { local base=$1 dest=$2; shift 2; local a=(); for p in "$@"; do a+=("$base/./$p"); done
  eval "$R" '"${a[@]}"' "$DEV:$dest/" || { log "FAILED $*"; return 1; }; log "done: $*"; }
ssh -o BatchMode=yes $DEV 'sudo -n -u appuser mkdir -p /mnt/data/slurm-results/_stage'
log start
sync $S /mnt/data/slurm-results input-preserving-20261105-tools deployment/vcfcache-0.6.0 deployment/vcfcache-native-pilot-20261023c \
  fastvep05/cost_model/cohort40.sh fastvep05/cost_model/cohort40_submit.sh fastvep05/cost_model/vep116_stack.sh fastvep05/cost_model/snpeff_stack.sh \
  fastvep05/cost_model/vep116_compare.py fastvep05/cost_model/snpeff_compare.py \
  apps-staging/ensembl-vep-116/vep.sif apps-staging/ensembl-vep-116/vep.sif.sha256 \
  apps-staging/ensembl-vep-116/homo_sapiens_vep_116_GRCh38.tar.gz apps-staging/ensembl-vep-116/homo_sapiens_vep_116_GRCh38.tar.gz.sha256 \
  apps-staging/fastvep/fastVEP-v0.5.0-x86_64-unknown-linux-gnu.tar.gz apps-staging/fastvep/fastVEP-v0.5.0-x86_64-unknown-linux-gnu.tar.gz.sha256 \
  apps-staging/fastvep/Homo_sapiens.GRCh38.116.gff3.gz apps-staging/fastvep/Homo_sapiens.GRCh38.116.gff3.gz.sha256
sync /mnt/data/apps/ensembl-vep/115/cachedir/homo_sapiens/115_GRCh38 /mnt/data/slurm-results/_stage/vepfasta \
  Homo_sapiens.GRCh38.dna.toplevel.fa.gz Homo_sapiens.GRCh38.dna.toplevel.fa.gz.fai Homo_sapiens.GRCh38.dna.toplevel.fa.gz.gzi
sync /home/appuser/.local/share/uv/python /mnt/data/slurm-results/_stage/uvpython cpython-3.12.3-linux-x86_64-gnu cpython-3.12-linux-x86_64-gnu
G=external_wgs/samples/GRCh38
sync /mnt/data/vcfcache_benchmarks /mnt/data/slurm-results/_stage/vcfcache_benchmarks bundled_zenodo_blueprints/gnomad_v4.1_GRCh38_joint_af001 \
  $(for s in kpgp/KPGP-00086 kpgp/KPGP-00128 sgdp/LP6005592-DNA_C05 sgdp/LP6005677-DNA_G01 sgdp/LP6005442-DNA_B03 sgdp/LP6005443-DNA_A07; do echo $G/$s.GRCh38.small_variants.vcf.gz $G/$s.GRCh38.small_variants.vcf.gz.tbi; done)
sync $S /mnt/data/slurm-results cohort40/prep cohort40/fastvep/parts cohort40/veprs/parts cohort40/vep116/parts cohort40/snpeff/parts \
  vep116/mission/parts snpeff/mission/parts
sync $S /mnt/data/slurm-results fastvep05/caches/fastvep050_clinical_grch38_af001 fastvep05/mission/done fastvep05/mission/sa16 fastvep05/mission/tracks1 \
  fastvep05/mission10/done fastvep05/mission10/sa12
sync $S /mnt/data/slurm-results veprs05/dist veprs05/data veprs05/mission/TABLES veprs05/mission/tables veprs05/caches/veprs05_clinical veprs/json_cache/GRCh38_native_20261023
sync $S /mnt/data/slurm-results vep116/mission/CUSTOM vep116/mission/custom snpeff/dist snpeff/mission/src
log DONE
