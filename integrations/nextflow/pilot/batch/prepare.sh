#!/usr/bin/env bash
# Stage once on a worker; /results is common to the Slurm executor.
set -euo pipefail
base=$PWD
R=/mnt/data/tmp/vep116-mission
CU=$R/custom T=$R/tables VDIR=$R/vepdir FORKS=8 STACK=full
source "$base/benchmarks/campaign/vep116_stack.sh"
test -f "$R/GWAS"
test "$(df -Pk . | awk 'END{print $4}')" -ge 60000000
apptainer exec release07.sif vcfcache --version | grep -Fx 0.7.0
$VEP --help | grep -E 'ensembl-vep +: 116\.3'
mkdir -p inputs cache
sha256sum release07.sif "$VS/vep.sif" "$R/c40/c_af001.bcf" "$FA.fai" > versions.sha256
for suffix in bcf bcf.csi; do
    cp "$R/c40/c_af001.$suffix" "cache/vcfcache_annotated.$suffix"
done
cp "$base/reference.yaml" cache/annotation.yaml
printf '%s\n' "--format vcf --dir $VDIR --hgvs --fasta $FA ${VFLAGS#*--fasta "$FA" }" > vep.args
samples=(KPGP-00128 KPGP-00086 LP6005443-DNA_A07 LP6005442-DNA_B03 LP6005592-DNA_C05 LP6005677-DNA_G01)
for kind in smoke batch; do
    echo $'id\tvcf\trecords' > "$kind.tsv"
done
for assay in panel wgs wes; do
    kind=batch
    case $assay in
        panel) bed=(-R "$base"/regions/acmg*.bed); count=2; kind=smoke;;
        wgs) bed=(); count=3;;
        wes) bed=(-R "$base"/regions/twist*.bed); count=6;;
    esac
    for sample in "${samples[@]:0:count}"; do
        original=$(awk -v s="$sample" '$2==s && $3=="evaluation" && $5=="GRCh38"{print $6}' /results/cohort40/prep/samples.tsv)
        id=${assay}_$sample
        output=$base/inputs/$id.vcf.gz
        bcftools view "${bed[@]}" "$original" --no-version -Oz1 --threads 8 -W=tbi -o "$output"
        n=$(bcftools index -n "$output")
        test "$n" -gt 0
        if [[ $assay == wgs ]]; then test "$n" = "$(bcftools index -n "$original")"; fi
        printf '%s\t%s\t%s\n' "$id" "$output" "$n" >> "$kind.tsv"
    done
done
sha256sum batch.tsv inputs/* cache/* vep.args >> versions.sha256
touch READY
