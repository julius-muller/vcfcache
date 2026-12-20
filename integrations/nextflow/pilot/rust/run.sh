#!/usr/bin/env bash
set -euo pipefail
base=$PWD
pilot=$base/integrations/nextflow/pilot/rust
export JAVA_HOME=/results/snpeff/dist/jre TERM=dumb NXF_HOME=$base NXF_VER=25.10.2 NXF_OFFLINE=true
export PATH="$base:$PATH"
tool=$1
case $tool in
    fastvep) data=mission-wgsf; exe=/mnt/data/apps/fastvep/0.5.0/bin/fastvep ;;
    veprs) data=veprs-mission; dist=vep-0.5.0-x86_64-unknown-linux-gnu; exe=/results/veprs05/dist/$dist/$dist/vep ;;
    *) exit 2 ;;
esac
"$exe" --version | grep -F '0.5.0'
input=$base/inputs/wes_KPGP-00128.vcf.gz
root=$base/rust-$tool-$SLURM_JOB_ID
mkdir "$root"
cd "$root"
mkdir cache
for ext in bcf bcf.csi; do
    ln -s "/mnt/data/tmp/$data/c40/c_af001.$ext" "cache/vcfcache_annotated.$ext"
done
test "$(bcftools index -n cache/vcfcache_annotated.bcf)" = 18869857
printf '%s\n' 'genome_build: GRCh38' 'must_contain_info_tag: CSQ' "required_tool_version: '0.5.0'" \
  "annotation_cmd: bash $pilot/annotate.sh $tool \${INPUT_BCF} 8 true" > cache/annotation.yaml
sha256sum "$exe" "$pilot/annotate.sh" "$input" "$base/release07.sif" > versions.sha256
hostname | tee worker.txt
arms=(cached direct)
extra=()
if [[ -n ${2:-} ]]; then
    # Compare against the same direct result on this worker. No resumed tasks.
    [[ $2 =~ ^[0-9]+$ ]]
    prior=$base/rust-$tool-$2
    test -f "$prior/status"
    cmp versions.sha256 "$prior/versions.sha256"
    cmp worker.txt "$prior/worker.txt"
    mkdir direct
    ln -s "$prior/direct/published" direct/published
    arms=(cached)
    extra=(-c "$pilot/local-merge.config")
fi
for arm in "${arms[@]}"; do
    enabled=false
    if [[ $arm == cached ]]; then enabled=true; fi
    mkdir "$arm"
    cd "$arm"
    start=$(date +%s%N)
    nextflow run "$pilot" "${extra[@]}" -ansi-log false -with-trace tasks.tsv --input "$input" \
      --cache "$root/cache" --recipe "$tool" --vcfcache_image "$base/release07.sif" \
      --cached "$enabled" --outdir "$PWD/published"
    printf '%s\t%s\n' "$arm" "$(( $(date +%s%N) - start ))" | tee -a "$root/elapsed_ns.tsv"
    cd "$root"
done
bash "$pilot/compare.sh" "$input" "$tool"
