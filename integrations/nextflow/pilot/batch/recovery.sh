#!/usr/bin/env bash
# Run only against fresh synthetic fixtures. An interrupted merge must not
# publish a partial pair. Then change just one sample, leaving the other intact.
set -euo pipefail
pilot=$(cd "$(dirname "$0")" && pwd)
demo=$(cd "$(dirname "$0")/../../examples/demo" && pwd)
sandbox=$(mktemp -d)
echo "Test work: $sandbox"
cd "$sandbox"
bash "$demo/prepare.sh" fixtures
run=(nextflow run "$demo" -c "$pilot/interrupt.config" -ansi-log false --outdir results)
if "${run[@]}" -with-trace interrupted.tsv; then
    echo "Expected the synthetic annotation failure" >&2
    exit 1
fi
grep 'EXTERNAL_ANNOTATOR .*FAILED' interrupted.tsv
test ! -e results/mixed.identifiers.vcf.gz
touch ready
"${run[@]}" -resume -with-trace start.tsv
grep 'VCFCACHE_LOOKUP (mixed:.*CACHED' start.tsv
bash "$demo/verify.sh" fixtures results start.tsv
# Simulate a lost work product without editing the published output.
result=$(find work -type f -name mixed.identifiers.vcf.gz -print -quit)
mv "$result" "$sandbox/held.vcf.gz"
"${run[@]}" -resume -with-trace repair.tsv
test "$(grep -c CACHED repair.tsv)" = 4
grep 'VCFCACHE_MERGE (mixed:.*COMPLETED' repair.tsv
bash "$demo/verify.sh" fixtures results repair.tsv
# New values and new index for mixed only. Check both the trace and the data.
bcftools view -r chr1 -Oz -W=tbi -o changed.vcf.gz fixtures/mixed.vcf.gz
mv fixtures/mixed.vcf.gz original.vcf.gz
mv fixtures/mixed.vcf.gz.tbi original.vcf.gz.tbi
mv changed.vcf.gz fixtures/mixed.vcf.gz
mv changed.vcf.gz.tbi fixtures/mixed.vcf.gz.tbi
"${run[@]}" -resume -with-trace changed.tsv
test "$(grep -c 'allhits:.*CACHED' changed.tsv)" = 2
test "$(grep -c 'mixed:.*COMPLETED' changed.tsv)" = 3
test "$(bcftools index -n results/mixed.identifiers.vcf.gz)" = 3
diff -u <(bcftools view -H -r chr1 fixtures/mixed.expected.bcf) <(bcftools view -H results/mixed.identifiers.vcf.gz)
diff -u <(bcftools view -H fixtures/allhits.expected.bcf) <(bcftools view -H results/allhits.identifiers.vcf.gz)
