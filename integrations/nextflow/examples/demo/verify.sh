#!/usr/bin/env bash
set -euo pipefail
for sample in mixed allhits; do
    result="$2/$sample.identifiers.vcf.gz"
    bcftools index -n "$result"
    diff -u <(bcftools view -H "$1/$sample.expected.bcf") <(bcftools view -H "$result")
done
test "$(grep -c EXTERNAL_ANNOTATOR "$3")" = 1
grep 'EXTERNAL_ANNOTATOR (mixed:' "$3"
