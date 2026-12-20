#!/usr/bin/env bash
# One exclusive Slurm job per paired sample/assay. Stage files as described in README.
set -euo pipefail
base=$PWD
pilot=$base/integrations/nextflow/pilot
sample=$1 assay=$2 rotation=$3
job=$SLURM_JOB_ID
out=$base/jobs/$job
mkdir -p "$out"
export TERM=dumb JAVA_HOME=/results/snpeff/dist/jre NXF_OFFLINE=true NXF_VER=25.10.2
export NXF_HOME=$base
export VEP_IMAGE=/mnt/data/apps/ensembl-vep/116/vep.sif
vc=$base/release07.sif
PY=/results/deployment/vcfcache-native-pilot-20261023c/.venv/bin/python
R=/mnt/data/tmp/vep116-mission
CU=$R/custom T=$R/tables VDIR=$R/vepdir FORKS=8 STACK=full
source "$base/benchmarks/campaign/vep116_stack.sh"
input=$(awk -v s="$sample" '$2==s && $5=="GRCh38" {print $6}' /results/cohort40/prep/samples.tsv)
test -s "$input"
test -f "$R/GWAS"
test -s "$R/c40/c_af001.bcf.csi"
test "$(df -Pk /mnt/data | awk 'END {print $4}')" -gt 30000000
parent=/mnt/data/tmp
if [[ $assay == scheduler ]]; then parent=$base; fi
w=$(mktemp -d "$parent/nfpilot-$job.XXXXXXXX")
cd "$w"
echo "Scratch: $w"
printf '%s\t%s\t%s\t%s\t%s\n' "$job" "$(hostname)" "$sample" "$assay" "$rotation" > "$out/job.tsv"
lscpu > "$out/cpu.txt"
grep Cpus_allowed_list /proc/self/status >> "$out/cpu.txt"
apptainer exec "$vc" vcfcache --version | grep -Fx 0.7.0
$VEP --help | grep -E 'ensembl-vep +: 116\.3'
sha256sum "$VEP_IMAGE" "$vc" "$pilot/run.sh" "$pilot/pilot.config" "$base/benchmarks/campaign/vep116_stack.sh" > "$out/versions.sha256"
cp -r /results/veprs05/caches/veprs05_clinical/workflow .
cache=$w/cache/af001
mkdir -p "$cache" blueprint tmp
for suffix in bcf bcf.csi; do
    ln -s "$R/c40/c_af001.$suffix" "$cache/vcfcache_annotated.$suffix"
done
# Same streaming command as the manuscript. Standalone includes conversion
# to indexed VCF.gz, so all three arms deliver the same file type.
printf '%s\n' "genome_build: GRCh38" 'must_contain_info_tag: CSQ' "required_tool_version: '116.3'" \
    "annotation_cmd: >-" \
    "  \${params.bcftools_cmd} view \${INPUT_BCF} -Ov | \${params.annotation_tool_cmd} $VFLAGS -i STDIN -o STDOUT | \${params.bcftools_cmd} view -Ob1 -W --threads 8 -o \${OUTPUT_BCF}" > "$cache/annotation.yaml"
printf '%s\n' "genome_build: GRCh38" "annotation_tool_cmd: $VEP" "bcftools_cmd: bcftools" \
    "threads: 8" "temp_dir: $w/tmp" "tool_version_command: $VEP --help | awk '/ensembl-vep/ {print \$NF}'" > "$cache/params.snapshot.yaml"
cp "$cache/"*.yaml "$out/"
case $assay in
    wgs) regions=(); repeats=1;;
    wes) regions=(-R "$base"/regions/twist*.bed); repeats=3;;
    panel|smoke|scheduler) regions=(-R "$base"/regions/acmg*.bed); repeats=3;;
    *) exit 2;;
esac
bcftools view "${regions[@]}" "$input" -Oz1 -o "$w/input.vcf.gz" --write-index=tbi --threads 8
n=$(bcftools index -n "$w/input.vcf.gz")
echo "Input: $n"
test "$n" -gt 0
# nf-core module sets --vcf, --offline, --no_stats, --assembly, --cache,
# --dir_cache, --cache_version and --fork. Reuse the campaign plugin list.
args="--format vcf --dir $VDIR --hgvs --fasta $FA ${VFLAGS#*--fasta "$FA" }"
printf '%s\n' "$args" > "$out/vep.args"
export PATH="$base:$PATH"
nf() {
    local profile=apptainer
    if [[ $assay == scheduler ]]; then profile=apptainer,scheduler; fi
    "$base/nextflow" run "$base/integrations/nextflow/examples/vep" \
        -c "$pilot/pilot.config" -profile "$profile" -ansi-log false -with-trace "$out/$key.trace" \
        --vcfcache_image "$vc" --input "$w/input.vcf.gz" --id sample --recipe af001 \
        --cache "$cache" --vep_cache "$VS/cachedir" --release 116 "--vep_args=$args" \
        --outdir "$PWD/published"
}
standalone() {
    PYTHONPATH=$base "$PY" -m vcfcache.cli annotate -a "$cache" -y "$cache/params.snapshot.yaml" \
        -i "$w/input.vcf.gz" -o sample.bcf --statistics light --stats-dir stats -v "$@"
    bcftools view --no-version -Oz --write-index=tbi -o result.vcf.gz --threads 8 sample.bcf
}
split() {
    local run=(apptainer exec -B /mnt/data:/mnt/data -B /results:/results "$vc" vcfcache)
    "${run[@]}" lookup -a "$cache" -i "$w/input.vcf.gz" -o lookup --threads 8
    $VEP -i lookup/misses.vcf.gz -o external.vcf.gz --vcf --offline --no_stats --force_overwrite \
        $args --compress_output bgzip --assembly GRCh38 --species homo_sapiens --cache \
        --cache_version 116 --dir_cache "$VS/cachedir" --fork 8
    apptainer exec -B /mnt/data:/mnt/data "$VEP_IMAGE" tabix external.vcf.gz
    "${run[@]}" merge -d lookup -i external.vcf.gz -o sample.af001.vcf.gz --threads 8 --tool-version 116.3
    mkdir published
    cp lookup/statistics.json published/sample.af001.lookup.json
    cp sample.af001.vcf.gz* published/
}

run() {
    local key=$1 arm=${1:0:1} file=result.vcf.gz
    mkdir "$w/$key"
    cd "$w/$key"
    echo "$(date -Is) $key start"
    # An exclusive node permits an approximate whole-node memory measurement.
    # Record scratch usage outside the symlinked reference data.
    (while true; do
        awk '/MemTotal/ {t=$2} /MemAvailable/ {print t-$2}' /proc/meminfo
        sleep 1
    done) > "$out/$key.memory_kib" &
    local monitor=$! start
    start=$(date +%s%N)
    case $arm in
        A) standalone;;
        B) split; file=published/sample.af001.vcf.gz;;
        C) nf; file=published/sample.af001.vcf.gz;;
        D) standalone --uncached;;
    esac
    local ns=$(( $(date +%s%N) - start ))
    kill "$monitor" 2>/dev/null || true
    wait "$monitor" 2>/dev/null || true
    echo "$(date -Is) $key finished $ns ns"
    test "$n" = "$(bcftools index -n "$file")"
    if [[ $arm == A || $arm == D ]]; then
        cp stats/*/compare_stats.yaml "$out/$key.yaml"
    fi
    if [[ $arm == B || $arm == C ]]; then
        cp published/sample.af001.lookup.json "$out/$key.lookup.json"
        cp published/sample.af001.vcf.gz.statistics.json "$out/$key.merge.json"
    fi
    ln -s "$PWD/$file" "$w/$key.vcf.gz"
    printf '%s\t%s\t%s\t%s\n' "$key" "$ns" "$n" "$(du -sb . | cut -f1)" >> "$out/runs.tsv"
    cd "$w"
}
if [[ $assay == smoke || $assay == scheduler ]]; then
    if [[ $assay == smoke ]]; then
        run A0
        run B0
        run C0
        run D0
        "$PY" "$pilot/validate.py" "$out" "$n" D0 A0 B0 C0
    else
        run C0
    fi
    touch "$out/PASS"
    exit 0
fi
# Cycle the first arm across samples, and across the three short-assay rounds.
orders=(ABC BCA CAB)
for ((i=0;i<repeats;i++)); do
    order=${orders[$(((i+rotation)%3))]}
    for j in 0 1 2; do
        run "${order:j:1}$i"
    done
    "$PY" "$pilot/validate.py" "$out" "$n" "A$i" "B$i" "C$i"
done
touch "$out/PASS"
