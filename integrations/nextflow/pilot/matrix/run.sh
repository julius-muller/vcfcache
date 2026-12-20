#!/usr/bin/env bash
# One fresh job per triplet. All timed work, including publication, is local.
set -euo pipefail
umask 077
base=$PWD
pilot=$base/integrations/nextflow/pilot/matrix
tool=$1 assay=$2 sample=$3 order=$4 site=$5
job=$SLURM_JOB_ID
out=$base/jobs/$job
mkdir "$out"
[[ $(hostname -s) != sl-w5 ]]
test "$(df -Pk /mnt/data/tmp | awk 'END{print $4}')" -ge 26000000
w=$(mktemp -d "/mnt/data/tmp/nfmatrix-$job.XXXXXXXX")
trap 'echo "Failed at line $LINENO, scratch $w" >&2' ERR
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$job" "$site" "$(hostname -s)" "$tool" "$assay" "$sample" "$order" "$w" > "$out/job.tsv"
export TERM=dumb JAVA_HOME=/results/snpeff/dist/jre NXF_OFFLINE=true NXF_VER=25.10.2
export NXF_HOME=$base PATH="$base:$PATH"
PY=/results/deployment/vcfcache-native-pilot-20261023c/.venv/bin/python
cd "$w"
src=$(awk -v s="$sample" '$2==s && $3=="evaluation" && $5=="GRCh38"{print $6}' /results/cohort40/prep/samples.tsv)
test -s "$src"
case $assay in
    wgs) bed=();;
    wes) bed=(-R "$base"/regions/twist*.bed);;
    panel) bed=(-R "$base"/regions/acmg*.bed);;
    *) exit 2;;
esac
bcftools view "${bed[@]}" "$src" --no-version -Oz1 --threads 8 -W=tbi -o input.vcf.gz
n=$(bcftools index -n input.vcf.gz)
test "$n" -gt 0
if [[ $assay == wgs ]]; then test "$n" = "$(bcftools index -n "$src")"; fi
tag=CSQ
case $tool in
    fastvep) data=mission-wgsf; ver=0.5.0
        /mnt/data/apps/fastvep/0.5.0/bin/fastvep --version | grep -Fx 'fastvep 0.5.0' ;;
    veprs) data=veprs-mission; ver=0.5.0; dist=vep-0.5.0-x86_64-unknown-linux-gnu
        /results/veprs05/dist/$dist/$dist/vep --version | grep -Fx 'vep 0.5.0' ;;
    snpeff) data=snpeff-mission; ver=5.4c; tag=ANN
        "$JAVA_HOME/bin/java" -jar /results/snpeff/dist/snpEff/snpEff.jar -version 2>&1 | grep -F "$ver"
        test -s /mnt/data/tmp/snpeff-mission/src/dbsnp_g5.vcf.sidx ;;
    vep116) data=vep116-mission; ver=116.3
        test -f /mnt/data/tmp/vep116-mission/GWAS
        apptainer exec /mnt/data/apps/ensembl-vep/116/vep.sif vep --help | grep -E 'ensembl-vep +: 116\.3' ;;
    *) exit 2 ;;
esac
cache=$w/cache/af001
mkdir -p "$cache" tmp blueprint
cp -r /results/veprs05/caches/veprs05_clinical/workflow .
if [[ $tool == snpeff ]]; then
    test -f "$base/snpeff-utf8/READY"
    cp "$base"/snpeff-utf8/cache.bcf{,.csi} "$w/"
    (cd "$w" && sha256sum -c "$base/snpeff-utf8/cache.sha256")
    cp "$base/snpeff-utf8/cache.sha256" "$out/"
    source_cache=$w/cache.bcf
else
    source_cache=/mnt/data/tmp/$data/c40/c_af001.bcf
fi
ln -s "$source_cache" "$cache/vcfcache_annotated.bcf"
ln -s "$source_cache.csi" "$cache/vcfcache_annotated.bcf.csi"
test "$(bcftools index -n "$cache/vcfcache_annotated.bcf")" = 18869857
apptainer exec "$base/release07.sif" vcfcache --version | grep -Fx 0.7.0
PYTHONPATH=$base "$PY" -m vcfcache.cli --version | grep -Fx 0.7.0
printf '%s\n' 'genome_build: GRCh38' "must_contain_info_tag: $tag" "required_tool_version: '$ver'" \
  "annotation_cmd: >-" \
  '  ${params.bcftools_cmd} view ${INPUT_BCF} -Ov | ${params.annotation_tool_cmd} | ${params.bcftools_cmd} view -Ob1 -W --threads 8 -o ${OUTPUT_BCF}' > "$cache/annotation.yaml"
printf '%s\n' 'genome_build: GRCh38' "annotation_tool_cmd: bash $pilot/stream.sh $tool $assay true" \
    'bcftools_cmd: bcftools' 'threads: 8' "temp_dir: $w/tmp" > "$cache/params.snapshot.yaml"
cp "$cache/"*.yaml "$out/"
sha256sum input.vcf.gz "$pilot"/*.{nf,sh,config,py} "$pilot/../rust/annotate.sh" > "$out/versions.sha256"
run() {
    local arm=$1 enabled=false file=published/direct.vcf.gz
    mkdir "$w/$arm"
    cd "$w/$arm"
    echo "$(date -Is) $arm start"
    local start=$(date +%s%N)
    if [[ $arm == S ]]; then
        PYTHONPATH=$base "$PY" -m vcfcache.cli annotate -a "$cache" -y "$cache/params.snapshot.yaml" \
          -i "$w/input.vcf.gz" -o sample.bcf --statistics light --stats-dir stats -v
        mkdir published
        bcftools view --no-version -Oz -W=tbi --threads 8 -o "$file" sample.bcf
    else
        if [[ $arm == C ]]; then enabled=true; file=published/$assay.$tool.vcf.gz; fi
        nextflow run "$pilot" -ansi-log false -with-trace tasks.tsv --input "$w/input.vcf.gz" \
          --cache "$cache" --recipe "$tool" --assay "$assay" --vcfcache_image "$base/release07.sif" \
          --cached "$enabled" --outdir "$PWD/published"
    fi
    local ns=$(( $(date +%s%N) - start ))
    echo "$(date -Is) $arm $ns"
    test "$n" = "$(bcftools index -n "$file")"
    test -s "$file.tbi"
    if [[ $arm == S ]]; then
        cp stats/*/compare_stats.yaml "$out/S.yaml"
    else
        cp tasks.tsv "$out/$arm.trace"
        if [[ $arm == C ]]; then cp published/*.lookup.json "$out/C.lookup.json"; fi
    fi
    ln -s "$PWD/$file" "$w/$arm.vcf.gz"
    printf '%s\t%s\t%s\n' "$arm" "$ns" "$n" >> "$out/runs.tsv"
    cd "$w"
}
[[ $order =~ ^(DCS|DSC|CSD|CDS|SDC|SCD)$ ]]
for i in 0 1 2; do run "${order:i:1}"; done
"$PY" "$pilot/validate.py" "$out" "$tool" "$n"
touch "$out/PASS"
echo "PASS $job"
# Disposable private scratch only; retain failed cells for recovery.
if [[ $w =~ ^/mnt/data/tmp/nfmatrix-[0-9]+\.[[:alnum:]]{8}$ && -f $out/PASS ]]; then
    cd "$base"
    rm -rf --one-file-system -- "$w"
fi
