#!/usr/bin/env bash
# End-to-end CLI overhead, not a prediction of biological annotation cost.
# Use an empty directory; optionally set BASELINE to a v0.6.2 executable.
set -euo pipefail
example=$(cd "$(dirname "$0")" && pwd)
awk 'BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=1,length=1000000>"
    print "##INFO=<ID=CLNVAR,Number=1,Type=String,Description=\"Synthetic\">"
    print "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    for (i=1;i<=100000;i++) print "1\t" i "\t.\tA\tG\t.\tPASS\tCLNVAR=test"
}' | bcftools view -Ob -W -o reference.bcf
bcftools annotate -x INFO -Oz --write-index=tbi -o sample.vcf.gz reference.bcf
bcftools view -e 'POS%10=0' -Ob -W -o bp.bcf sample.vcf.gz
export EXAMPLE_REFERENCE="$PWD/reference.bcf"
vcfcache blueprint-init -q -i bp.bcf -o sites -y "$example/params.yaml"
vcfcache cache-build -q -d sites -n identifiers -a "$example/annotation.yaml" -y "$example/params.yaml"
cache=sites/cache/identifiers
for i in 1 2 3 4 5; do
    for mode in ${BASELINE:+baseline} standalone split; do
        start=$(date +%s%N)
        target="$mode-$i.bcf"
        if [[ $mode == split ]]; then
            vcfcache lookup -q -a "$cache" -i sample.vcf.gz -o "lookup-$i" --threads 2
            bcftools annotate -a reference.bcf -c INFO/CLNVAR --pair-logic exact -Ob -W \
                -o "new-$i.bcf" "lookup-$i/misses.vcf.gz"
            vcfcache merge -q -d "lookup-$i" -i "new-$i.bcf" -o "$target" --threads 2
        else
            cmd=vcfcache
            if [[ $mode == baseline ]]; then cmd="$BASELINE"; fi
            "$cmd" annotate -q -a "$cache" -y "$example/params.yaml" -i sample.vcf.gz -o "$target" --statistics none
        fi
        elapsed=$(( $(date +%s%N) - start ))
        printf '%s\t%s\t%s\n' "$mode" "$i" "$elapsed"
        test "$(bcftools index -n "$target")" = 100000
        diff -q <(bcftools view -H reference.bcf) <(bcftools view -H "$target")
    done
done
