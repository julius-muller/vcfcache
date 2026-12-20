#!/usr/bin/env bash
# Copy only reports and logs, never variant files or Nextflow work directories.
set -euo pipefail
pilot=$(cd "$(dirname "$0")" && pwd)
target=${1:?local report directory}
run=${2:-nf07-246d1f2ca-20261219}
[[ $run =~ ^[A-Za-z0-9_-]+$ ]]
for cluster in dev prod; do
    host=10.133.255.21
    if [[ $cluster == prod ]]; then host=10.133.241.128; fi
    mkdir -p "$target/raw/$cluster"
    rsync -rt --include='/jobs/***' --include='/log/***' --include='/campaign.tsv' --exclude='*' \
        "ubuntu@$host:/mnt/data/slurm-results/$run/" "$target/raw/$cluster/"
done
python3 "$pilot/report.py" "$target" "$target/raw/dev" "$target/raw/prod"
Rscript --vanilla "$pilot/plot.R" "$target"
