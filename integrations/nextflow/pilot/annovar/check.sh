#!/usr/bin/env bash
# Run in a new private work directory, outside the source tree.
set -euo pipefail
pilot=$(cd "$(dirname "$0")" && pwd)
export ANNOVAR_RUNNER="$pilot/annotate.sh"
: "${ANNOVAR_DIR:?absolute path to the licensed ANNOVAR installation}"
input=$(realpath "$1")
cache=$(realpath "$2")
(cd "$ANNOVAR_DIR" && sha256sum -c "$pilot/refgene.sha256")
mkdir direct standalone split nextflow
n=$(bcftools index -n "$input")
test "$n" -gt 0
run() (
    cd "$1"
    start=$(date +%s%N)
    case $1 in
        direct)
            bash "$ANNOVAR_RUNNER" "$input" annotated.bcf
            bcftools view -Oz -W=tbi -o result.vcf.gz annotated.bcf;;
        standalone)
            vcfcache annotate -q -a "$cache" -y "$pilot/params.yaml" -i "$input" \
                -o annotated.bcf --statistics none
            bcftools view -Oz -W=tbi -o result.vcf.gz annotated.bcf;;
        split)
            vcfcache lookup -a "$cache" -i "$input" -o lookup --threads 2
            bash "$ANNOVAR_RUNNER" lookup/misses.vcf.gz misses.bcf
            vcfcache merge -d lookup -i misses.bcf -o result.vcf.gz --threads 2;;
        nextflow)
            nextflow run "$pilot" -ansi-log false -with-trace trace.tsv \
                --input "$input" --cache "$cache" --outdir "$PWD/published";;
    esac
    elapsed=$(( $(date +%s%N) - start ))
    printf '%s\t%s\n' "$1" "$elapsed" >> ../elapsed_ns.tsv
)
for arm in direct standalone split nextflow; do
    run "$arm"
done
for file in {direct,standalone,split}/result.vcf.gz nextflow/published/sample.refgene.vcf.gz; do
    test "$(bcftools index -n "$file")" = "$n"
    bcftools view -H "$file" | sha256sum | cut -d' ' -f1 >> records.sha256
    bcftools view -h "$file" | grep -E '^##(INFO|FORMAT)=|^#CHROM' | LC_ALL=C sort | \
        sha256sum | cut -d' ' -f1 >> headers.sha256
done
for check in records headers; do
    test "$(sort -u "$check.sha256" | wc -l)" -eq 1 || { echo "Different $check" >&2; exit 1; }
done
echo "$n records and declarations match"
cat elapsed_ns.tsv
