#!/usr/bin/env bash
# Launch on a worker with /results mounted. No measured tasks on the coordinator.
set -euo pipefail
base=$PWD
pilot=$base/integrations/nextflow/pilot/batch
export BATCH_CLUSTER=$1
cohort=$2
export JAVA_HOME=/results/snpeff/dist/jre TERM=dumb NXF_HOME=$base NXF_VER=25.10.2 NXF_OFFLINE=true
export VEP_IMAGE=/mnt/data/apps/ensembl-vep/116/vep.sif
export PATH="$base:$PATH"
PY=/results/deployment/vcfcache-native-pilot-20261023c/.venv/bin/python
[[ $cohort == smoke || $cohort == batch ]]
if [[ $cohort == smoke ]]; then
    test "$(wc -l < smoke.tsv)" -eq 3
    test -s cache/vcfcache_annotated.bcf.csi
else
    test -e READY
    test -e smoke/PASS
    test "$(wc -l < batch.tsv)" -eq 10
fi
test "$(df -Pk . | awk 'END{print $4}')" -ge 50000000
if [[ -d $cohort && ${3:-} != recover ]]; then echo "Use a fresh run or recover"; exit 1; fi
# This harness is for the frozen pilot only. Never reuse this profile on
# mutable inputs. Guard both clusters against unstable NFS timestamps.
extra=(-c "$pilot/immutable.config")
manifest=versions.sha256
if [[ $cohort == smoke ]]; then
    manifest=smoke.sha256
    if [[ ! -e $manifest && ! -d $cohort ]]; then
        sha256sum smoke.tsv inputs/panel* cache/* vep.args release07.sif > "$manifest"
    fi
fi
verify() {
    (cd "$base" && grep -v '  /mnt/data/' "$manifest" | sha256sum -c --quiet -)
}
verify
mkdir -p "$cohort"
cd "$cohort"
mkdir "attempt-$SLURM_JOB_ID"
log=$PWD/attempt-$SLURM_JOB_ID
trap 'echo "$(date -Is) FAILED line $LINENO" >> "$log/status"' ERR
arms=(cached direct)
if [[ $BATCH_CLUSTER == prod ]]; then arms=(direct cached); fi
launch() {
    local arm=$1 mode=$2 enabled=false
    local resume=()
    if [[ $arm == cached ]]; then enabled=true; fi
    if [[ $mode == resume || ${3:-} == recover ]]; then resume=(-resume); fi
    mkdir -p "$arm"
    cd "$arm"
    echo "$(date -Is) $arm $mode" | tee -a "$log/status"
    local start
    start=$(date +%s%N)
    nextflow -log "$log/$arm.$mode.log" run "$pilot" -profile apptainer -c "$pilot/slurm.config" \
        "${extra[@]}" -ansi-log false "${resume[@]}" -with-trace "$log/$arm.$mode.trace" \
        --samples "$base/$cohort.tsv" --use_vcfcache "$enabled" --cache "$base/cache" \
        --vcfcache_image "$base/release07.sif" --vep_cache /mnt/data/apps/ensembl-vep/116/cachedir \
        "--vep_args=$(cat "$base/vep.args")" --outdir "$PWD/published"
    printf '%s\t%s\t%s\n' "$arm" "$mode" "$(( $(date +%s%N) - start ))" >> "$log/elapsed_ns.tsv"
    cd ..
}
for arm in "${arms[@]}"; do
    launch "$arm" first "${3:-}"
done
verify
for arm in "${arms[@]}"; do
    launch "$arm" resume
done
"$PY" "$pilot/check.py" "$base/$cohort.tsv" "$log" "$BATCH_CLUSTER"
"$PY" "$pilot/report.py" "$log" "$BATCH_CLUSTER"
echo "$(date -Is) PASS" >> "$log/status"
touch PASS
