#!/usr/bin/env bash
# Run after examples/demo/prepare.sh fixtures, from a clean scratch directory.
set -euo pipefail
example=$(cd "$(dirname "$0")" && pwd)
bash "$example/fixture.sh" tiny
bcftools view -r chr1 -Oz --write-index=tbi -o tiny/sample.vcf.gz fixtures/mixed.vcf.gz
vep=(nextflow run "$example" -c "$example/test.config" -profile docker -ansi-log false
     --vcfcache_image "${1:-vcfcache:split-test}" --input tiny/sample.vcf.gz
     --gtf tiny/tiny.gtf.gz --fasta tiny/tiny.fa --vep_args=--no_escape --recipe tiny --release 115)
"${vep[@]}" --use_vcfcache false --outdir direct
expected=direct/sample.tiny.vep.vcf.gz
test "$(bcftools index -n "$expected")" = 3

# Construct a one-hit test cache by retaining only the first annotated site.
mkdir tiny/cache
bcftools view -r chr1:5 -Ou "$expected" | bcftools annotate -x INFO/AF,INFO/AC,INFO/AN,INFO/DP -Ob -W -o tiny/cache/vcfcache_annotated.bcf
printf 'genome_build: GRCh38\nmust_contain_info_tag: CSQ\nrequired_tool_version: "115.2"\nannotation_cmd: "exit 99"\n' > tiny/cache/annotation.yaml
"${vep[@]}" --cache tiny/cache --outdir cached
actual=cached/sample.tiny.vcf.gz
test "$(bcftools index -n "$actual")" = 3
grep '"hits": 1,' cached/sample.tiny.lookup.json
diff -u <(bcftools view -H "$expected") <(bcftools view -H "$actual")
diff -u <(bcftools view -h "$expected" | grep '^##INFO=<ID=CSQ,') <(bcftools view -h "$actual" | grep '^##INFO=<ID=CSQ,')
