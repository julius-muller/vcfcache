#!/bin/bash
# Node-local installation on an ITCCdev worker (AMD EPYC Rome) for the CPU calibration of the
# 40-genome campaign: the same files the ITCCprod workers hold, from the installers ITCCprod used
# (/results/apps-staging, see its prep/install_*.sh) and from /results/_stage (staged by stage_dev.sh):
#   uv's CPython 3.12 (the deployment venv points to it), the GRCh38 blueprint and calibration genomes,
#   Ensembl VEP 116.3 (image, offline cache, FASTA of the 115 cache as on ITCCprod),
#   fastVEP 0.5.0 (release binary; transcript cache rebuilt from the same GFF3 and FASTA).
# Checks against ITCCprod's own records: the image's sha256, the fastVEP binary's sha256 and the
# transcript cache's sha256 (node_ready.json of sl-w1). Usage: sbatch -w <node> dev_node_setup.sh
set -euo pipefail
ST=/results/_stage; AS=/results/apps-staging
SIF_SHA=71e6113908e4011efdb633aefa46e9e34bac1f8f159d3a9d5c2e3915e83cc148
FV_SHA=8827bf3217e9cd35e4bb78eb92fb87f8654a093246bf1834ae4d7fe120a46325
TC_SHA=bd95c2322e34a8321f425b97da2899dadabbc1e4861d8694c54221bdc06e5bfe
log() { echo "[$(date -Is)] $*"; }
log "node $(hostname), $(lscpu | grep 'Model name' | sed 's/ \+/ /g')"
ls /results $ST $AS > /dev/null
# Python
mkdir -p /home/appuser/.local/share/uv/python
rsync -rlpt $ST/uvpython/ /home/appuser/.local/share/uv/python/   # no ACLs: the local disk cannot take the share's
/results/deployment/vcfcache-native-pilot-20261023c/.venv/bin/python -c "import sys; print('python', sys.version.split()[0])"
# blueprint and genomes
mkdir -p /mnt/data/vcfcache_benchmarks && rsync -rlpt $ST/vcfcache_benchmarks/ /mnt/data/vcfcache_benchmarks/
log "benchmarks: $(find /mnt/data/vcfcache_benchmarks -name '*.vcf.gz' | wc -l) genomes"
# Ensembl VEP 116.3
D=/mnt/data/apps/ensembl-vep/116; NEW=$D/cachedir/homo_sapiens/116_GRCh38
if [ ! -e $D/READY.GRCh38 ]; then
  rm -rf $D; mkdir -p $D/cachedir
  tar xzf $AS/ensembl-vep-116/homo_sapiens_vep_116_GRCh38.tar.gz -C $D/cachedir; test -s $NEW/info.txt
  cp $ST/vepfasta/Homo_sapiens.GRCh38.dna.toplevel.fa.gz* $NEW/
  cp $AS/ensembl-vep-116/vep.sif $D/vep.sif.tmp && chmod 755 $D/vep.sif.tmp && mv $D/vep.sif.tmp $D/vep.sif
  [ "$(sha256sum $D/vep.sif | cut -d' ' -f1)" = $SIF_SHA ] || { echo "FAILED: vep.sif differs"; exit 1; }
  apptainer exec -B /mnt/data:/mnt/data $D/vep.sif vep --help | grep -i "ensembl-vep"
  touch $D/READY.GRCh38
fi
log "VEP: $(du -sh $D | cut -f1)"
# fastVEP 0.5.0
F=/mnt/data/apps/fastvep/0.5.0; FD=$F/data/GRCh38
if [ ! -e $F/READY ]; then
  rm -rf $F; mkdir -p $F/bin $FD
  tar xzf $AS/fastvep/fastVEP-v0.5.0-x86_64-unknown-linux-gnu.tar.gz -C $F --strip-components=1
  mv -f $F/fastvep $F/bin/fastvep
  [ "$(sha256sum $F/bin/fastvep | cut -d' ' -f1)" = $FV_SHA ] || { echo "FAILED: fastvep binary differs"; exit 1; }
  # the plain FASTA of ITCCprod is the same Ensembl toplevel FASTA as VEP's bgzipped copy (same index)
  bgzip -dc $NEW/Homo_sapiens.GRCh38.dna.toplevel.fa.gz > $FD/Homo_sapiens.GRCh38.dna.toplevel.fa 2> /dev/null \
    || gzip -dc $NEW/Homo_sapiens.GRCh38.dna.toplevel.fa.gz > $FD/Homo_sapiens.GRCh38.dna.toplevel.fa
  cp $NEW/Homo_sapiens.GRCh38.dna.toplevel.fa.gz.fai $FD/Homo_sapiens.GRCh38.dna.toplevel.fa.fai
  gzip -dc $AS/fastvep/Homo_sapiens.GRCh38.116.gff3.gz > $FD/Homo_sapiens.GRCh38.116.gff3
  $F/bin/fastvep cache --gff3 $FD/Homo_sapiens.GRCh38.116.gff3 --fasta $FD/Homo_sapiens.GRCh38.dna.toplevel.fa \
    -o $FD/Homo_sapiens.GRCh38.fastvep.cache --no-progress
  # fastVEP 0.5.0 builds another cache from the same binary, GFF3 and FASTA on this CPU (2026-12-02: zstd
  # stream of 2.26 GB instead of 2.56 GB, the same on all six dev workers), so the calibration uses
  # ITCCprod's own cache file (staged from sl-w1); the rebuilt one stays beside it for comparison.
  TCF=$FD/Homo_sapiens.GRCh38.fastvep.cache
  if [ "$(sha256sum $TCF | cut -d' ' -f1)" != $TC_SHA ]; then
    mv $TCF $FD/Homo_sapiens.GRCh38.fastvep.cache.rebuilt
    cp $ST/prod.fastvep.cache $TCF
    [ "$(sha256sum $TCF | cut -d' ' -f1)" = $TC_SHA ] || { echo "FAILED: staged transcript cache differs"; exit 1; }
    log "transcript cache: ITCCprod's (rebuilt one differs, kept as .rebuilt)"
  fi
  touch $F/READY
fi
log "fastVEP: $(du -sh $F | cut -f1); $($F/bin/fastvep --version)"
df -h /mnt/data | tail -1
echo DONE
