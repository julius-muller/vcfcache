#!/usr/bin/env bash
# No variant files or command logs leave the cluster.
set -euo pipefail
umask 077
out=${1:?output directory}
root=${2:-nf07-matrix-20261221}
[[ $root =~ ^[a-zA-Z0-9_-]+$ ]]
pilot=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
for site in dev prod; do
    host=10.133.255.21
    if [[ $site == prod ]]; then host=10.133.241.128; fi
    tmp=$(mktemp "$out/$site.XXXXXX")
    ssh -o BatchMode=yes -o ConnectTimeout=12 "ubuntu@$host" \
      "sudo -n -u appuser bash -c 'cd /mnt/data/slurm-results/$root && python3 integrations/nextflow/pilot/matrix/summary.py'" > "$tmp" || exit 75
    test "$(wc -l < "$tmp")" = 37
    mv "$tmp" "$out/$site.tsv"
done
awk -F '\t' 'FNR>1 {s[$7]++} END {for(k in s) print k,s[k]}' "$out"/{dev,prod}.tsv
if grep -q $'\tINCOMPLETE\t' "$out"/{dev,prod}.tsv; then exit 1; fi
if grep -q $'\tACTIVE\t' "$out"/{dev,prod}.tsv; then exit 75; fi
Rscript --vanilla "$pilot/figure.R" "$out"
