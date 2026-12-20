#!/usr/bin/env bash
# No ignored fields. Only the ordering of INFO keys may differ.
set -euo pipefail
n=$(bcftools index -n "$1")
for arm in direct cached; do
    file=direct/published/direct.vcf.gz
    if [[ $arm == cached ]]; then file=cached/published/exome.$2.vcf.gz; fi
    test "$(bcftools index -n "$file")" = "$n"
    bcftools view -h "$file" | grep -E '^##(INFO|FORMAT|FILTER)=|^#CHROM' | LC_ALL=C sort > "$arm/header"
    bcftools view -H "$file" | LC_ALL=C gawk -F '\t' -v expected="$n" '
        BEGIN{OFS="\t"}
        {n=split($8,t,";");asort(t);$8=t[1];for(i=2;i<=n;i++)$8=$8";"t[i];print}
        END{if(NR!=expected)exit 1}' | sha256sum > "$arm/records.sha256"
done
diff -u direct/header cached/header
diff -u direct/records.sha256 cached/records.sha256
echo "PASS $n records" | tee status
