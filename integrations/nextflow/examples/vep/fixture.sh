#!/usr/bin/env bash
# A tiny noncoding transcript. No genome downloads, clinical data or Ensembl cache.
set -euo pipefail
mkdir "${1:?Provide a new fixture directory}"
cd "$1"
for chr in chr1 chr2 chr9; do
    echo ">$chr"
    echo AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
done > tiny.fa
printf 'chr1\tsim\texon\t1\t30\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_biotype "lncRNA"; transcript_biotype "lncRNA"; exon_number "1";\n' | bgzip > tiny.gtf.gz
tabix -p gff tiny.gtf.gz
