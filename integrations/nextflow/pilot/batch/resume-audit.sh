#!/usr/bin/env bash
# Dev-only audit from the retained, immutable VEP batch. Never retime or
# republish its original outputs. Run on a separate Slurm coordinator.
set -euo pipefail
umask 077
base=$PWD
pilot=$base/integrations/nextflow/pilot/batch
export BATCH_CLUSTER=dev JAVA_HOME=/results/snpeff/dist/jre TERM=dumb
export NXF_HOME=$base NXF_VER=25.10.2 NXF_OFFLINE=true PATH="$base:$PATH"
export VEP_IMAGE=/mnt/data/apps/ensembl-vep/116/vep.sif
py=/results/deployment/vcfcache-native-pilot-20261023c/.venv/bin/python
original=${1:?original attempt ID}
[[ $original =~ ^[0-9]+$ ]]
root=$base/recheck-$SLURM_JOB_ID
mkdir "$root"
verify() {
    # The preparation worker's private source BCF is not mounted here.
    # Require the identical staged digest, plus all other manifest entries.
    (cd "$base"
     sed 's@  /mnt/data/tmp/vep116-mission/c40/c_af001.bcf$@  cache/vcfcache_annotated.bcf@' versions.sha256 |
        sha256sum -c --quiet -)
    (cd "$root" && sha256sum -c --quiet frozen.sha256)
}
cd "$root"
sha256sum "$base/batch.tsv" "$base/batch/attempt-$original"/direct.*.trace > frozen.sha256
verify
test "$(wc -l < "$base/batch.tsv")" = 10
# Separate small control: preserve nine IDs and mixed hits, including all
# six exome subsets. Three dense slices exercise parallel lookup.
mkdir slices
head -1 "$base/batch.tsv" > slices.tsv
while read -r id vcf n; do
    out=$root/slices/$id.vcf.gz
    bcftools view -r chr1:1-12000000 --regions-overlap 0 -Oz1 -W=tbi -o "$out" "$vcf"
    count=$(bcftools index -n "$out")
    test "$count" -gt 0
    printf '%s\t%s\t%s\n' "$id" "$out" "$count" >> slices.tsv
done < <(tail -n+2 "$base/batch.tsv")
sha256sum slices.tsv slices/* >> frozen.sha256
launch() {
    local arm=$1 mode=$2 enabled=false
    local opts=()
    if [[ $mode == resume ]]; then opts+=(-resume); fi
    if [[ $arm == cached ]]; then enabled=true; fi
    if [[ $profile == frozen ]]; then opts+=(-c "$pilot/immutable.config"); fi
    mkdir -p "$arm"
    echo "$(date -Is) $caseid $arm $mode"
    (cd "$arm" && nextflow -log "$log/$arm.$mode.log" run "$pilot" -profile apptainer \
      -c "$pilot/slurm.config" "${opts[@]}" -ansi-log false -dump-hashes json \
      -with-trace "$log/$arm.$mode.trace" --samples "$manifest" --use_vcfcache "$enabled" \
      --cache "$base/cache" --vcfcache_image "$base/release07.sif" \
      --vep_cache /mnt/data/apps/ensembl-vep/116/cachedir "--vep_args=$(cat "$base/vep.args")" \
      --outdir "$PWD/published") > "$log/$arm.$mode.stdout"
}
run() {
    local caseid=$1 profile=$2 log=$root/$1/log manifest=$root/slices.tsv
    mkdir -p "$log"
    cd "$root/$caseid"
    verify
    if [[ $caseid == full ]]; then
        manifest=$base/batch.tsv
        ln -s "$base/batch/direct" direct
        cp "$base/batch/attempt-$original"/direct.*.trace "$log/"
        cmp "$log/direct.first.trace" "$base/batch/attempt-$original/direct.first.trace"
        echo 'Direct control: retained first and resume traces; no new direct measurement.'
    else
        launch direct first
    fi
    launch cached first
    verify
    launch cached resume
    if [[ $caseid != full ]]; then launch direct resume; fi
    verify
    "$py" "$pilot/check.py" "$manifest" "$log" dev
    touch "$log/PASS"
}
case ${2:?full, default or frozen} in
    full) run full frozen ;;
    default) run small default ;;
    frozen) run small frozen ;;
    *) exit 2 ;;
esac
echo "$(date -Is) PASS"
