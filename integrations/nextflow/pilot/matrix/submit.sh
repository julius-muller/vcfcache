#!/usr/bin/env bash
# Run as the benchmark user in a private, staged run directory on the head.
set -euo pipefail
site=$1
phase=$2
case "$phase" in pilot|all|snpeff|vep116|veprs|fastvep) ;; *) exit 2;; esac
test -f snpeff-utf8/READY
root=/results/${PWD##*/}
base=integrations/nextflow/pilot/matrix
case $site in
  dev) samples=(KPGP-00128 LP6005592-DNA_C05 LP6005443-DNA_A07); orders=(CSD SDC DCS); exclude=() ;;
  prod) samples=(KPGP-00086 LP6005442-DNA_B03 KPGP-00091); orders=(DSC CDS SCD); exclude=(--exclude=sl-w5) ;;
  *) exit 2 ;;
esac
submit() {
  local tool=$1 assay=$2 id sample=${samples[$3]} order=${orders[$3]}
  if [[ -f submitted.tsv ]] && awk -v t="$tool" -v a="$assay" -v s="$sample" \
      '$3==t && $4==a && $5==s{found=1} END{exit !found}' submitted.tsv; then return; fi
  local options=()
  if [[ -n ${gate:-} && ! -f jobs/$gate/PASS ]]; then
      options=(--dependency="afterok:$gate" --kill-on-invalid-dep=yes)
  fi
  id=$(sbatch --parsable "${options[@]}" "${exclude[@]}" -p benchmark --exclusive -N1 -c16 --mem=0 \
      -t 11:30:00 -J "m-$tool-$assay" -D "$root" -o "$root/log/%j.txt" \
      "$base/run.sh" "$tool" "$assay" "$sample" "$order" "$site")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$site" "$tool" "$assay" "$sample" "$order" | tee -a submitted.tsv
}
for tool in fastvep veprs vep116 snpeff; do submit "$tool" panel 0; done
if [[ $phase == pilot ]]; then exit; fi
for assay in wgs wes panel; do
    for tool in vep116 snpeff veprs fastvep; do
        if [[ $phase != all && $phase != "$tool" ]]; then continue; fi
        gate=$(awk -v t="$tool" '$3==t && $4=="panel"{print $1;exit}' submitted.tsv)
        [[ $gate =~ ^[0-9]+$ ]]
        for i in 1 0 2; do submit "$tool" "$assay" "$i"; done
    done
done
