#!/usr/bin/env bash
# Private installation only. This control is explicitly biallelic.
set -euo pipefail
: "${ANNOVAR_DIR:?absolute ANNOVAR installation path}"
input=$1
output=$2
bcftools view --no-version -Ov -o query.vcf "$input"
# A multi-ALT site would repeat the same INFO keys for successive alleles.
awk -F '\t' '!/^#/ && $5 ~ /,/ { print "Multi-ALT record: ANNOVAR INFO would repeat" > "/dev/stderr"; exit 1 }' query.vcf
perl "$ANNOVAR_DIR/table_annovar.pl" query.vcf "$ANNOVAR_DIR/humandb" \
    -buildver hg38 -protocol refGeneWithVer -operation g -nastring . \
    -vcfinput -remove -out annotated
# ANNOVAR appends fields to the empty INFO sentinel on sites-only inputs.
# Remove just that leading sentinel, never a missing annotation value.
awk 'BEGIN {FS=OFS="\t"} !/^#/ {sub(/^\.;ANNOVAR_DATE=/,"ANNOVAR_DATE=",$8)} 1' \
    annotated.hg38_multianno.vcf | bcftools view --no-version -Ob -W -o "$output"
