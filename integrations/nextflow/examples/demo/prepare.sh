#!/usr/bin/env bash
# Use the offline tutorial's seven synthetic sites and mock reference.
set -euo pipefail
example=$(cd "$(dirname "$0")" && pwd)
data=$(python -c 'from vcfcache.demo import get_demo_data_dir; print(get_demo_data_dir())')
mkdir "${1:?Provide a new fixture directory}"
cd "$1"
export EXAMPLE_REFERENCE="$PWD/reference.bcf"
bcftools view -Ob -W -o reference.bcf "$data/demo_bpext.bcf"
bcftools view -Oz --write-index=tbi -o mixed.vcf.gz "$data/demo_sample.vcf.gz"
bcftools view -r chr1:5 -Oz --write-index=tbi -o allhits.vcf.gz mixed.vcf.gz
vcfcache blueprint-init -q -i "$data/demo_bp.bcf" -o sites -y "$example/params.yaml"
vcfcache cache-build -q -d sites -n identifiers -a "$example/annotation.yaml" -y "$example/params.yaml"
vcfcache lookup -q -a sites/cache/identifiers -i allhits.vcf.gz -o bypass
for sample in mixed allhits; do
    vcfcache annotate -q -a sites/cache/identifiers -y "$example/params.yaml" \
        -i "$sample.vcf.gz" -o "$sample.expected.bcf" --statistics none
done
