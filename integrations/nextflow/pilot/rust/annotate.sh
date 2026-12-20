#!/usr/bin/env bash
# Full public campaign recipe. Keep the same host binary for both paths.
set -euo pipefail
tool=$1 input=$2 cpus=$3 cached=$4
run_annotator() {
local -a cmd
case $tool in
fastvep)
  root=/mnt/data/apps/fastvep/0.5.0
  ref=$root/data/GRCh38/Homo_sapiens.GRCh38
  width=16
  if [[ $cached == true ]]; then width=10; fi
  export RAYON_NUM_THREADS=$cpus
  cmd=("$root/bin/fastvep" annotate --input - --output - --output-format vcf
       --transcript-cache "$ref.fastvep.cache" --fasta "$ref.dna.toplevel.fa"
       --hgvs --no-progress --sa-dir "/mnt/data/tmp/mission-wgsf/sa$width")
  ;;
veprs)
  dist=vep-0.5.0-x86_64-unknown-linux-gnu
  T=/mnt/data/tmp/veprs-mission/tables D=/results/veprs05/data
  G=""; for f in AF AC AN nhomalt AF_afr AF_amr AF_asj AF_eas AF_fin AF_mid AF_nfe AF_remaining AF_sas; do G="$G,gnomAD_$f"; done
  PL="--plugin dbNSFP,$T/clinvar.tsv.gz,CV_CLNSIG,CV_REVSTAT,CV_CLNDN --plugin dbNSFP,$T/gnomad.tsv.gz$G --plugin dbNSFP,$T/dbsnp.tsv.gz,dbSNP_RS"
  PL="$PL --plugin REVEL,file=$D/new_tabbed_revel_grch38.tsv.gz --plugin AlphaMissense,$D/AlphaMissense_hg38.tsv.gz"

  PL="$PL --plugin SpliceAI,snv=$T/spliceai_snv.vcf.gz,indel=$T/spliceai_indel.vcf.gz --plugin dbNSFP,$T/phylop.tsv.gz,PhyloP"
  PL="$PL --plugin dbNSFP,$T/trackA.tsv.gz,TrackA_P,TrackA_Q --plugin dbNSFP,$T/trackB.tsv.gz,TrackB_P,TrackB_Q"
  PL="$PL --plugin pLI,$D/pLI_values.txt --plugin LoFtool,$D/LoFtool_scores.txt --plugin GWAS,file=$D/gwas-catalog-download-associations-alt-full.tsv"
  read -ra plugins <<< "$PL"
  cmd=("/results/veprs05/dist/$dist/$dist/vep" --assembly GRCh38
       --json_cache /results/veprs/json_cache/GRCh38_native_20261023 --fork "$cpus"
       --vcf --no_stats --format vcf --input_file STDIN --output_file STDOUT --hgvs
       --fasta /mnt/data/apps/ensembl-vep/116/cachedir/homo_sapiens/116_GRCh38/Homo_sapiens.GRCh38.dna.toplevel.fa.gz
       "${plugins[@]}")
  ;;
*) exit 2 ;;
esac
  "${cmd[@]}"
}
if [[ $input == - ]]; then run_annotator; exit; fi
bcftools view --no-version -Ov "$input" | run_annotator | bcftools view --no-version -Oz -W=tbi --threads "$cpus" -o direct.vcf.gz
