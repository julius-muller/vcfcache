#!/usr/bin/env bash
# Run as the benchmark user on the head from /mnt/data/slurm-results/<run>.
set -euo pipefail
gate=$1
root=/results/${PWD##*/}
test -s integrations/nextflow/pilot/run.sh
test -d log
set -o noclobber
exec 3>campaign.tsv
samples=(KPGP-00128 KPGP-00086 LP6005443-DNA_A07)
avoid=()
if [[ $(hostname -s) == sl-head ]]; then avoid=(-x sl-w5); fi
for assay in wgs wes panel; do
    for i in 0 1 2; do
        sample=${samples[i]}
        id=$(sbatch --parsable -p benchmark --exclusive -N1 --ntasks=1 --cpus-per-task=16 \
            -t 05:00:00 --dependency="afterok:$gate" --kill-on-invalid-dep=yes "${avoid[@]}" \
            -D "$root" -J "nf-$assay-$i" -o "$root/log/%j.txt" \
            integrations/nextflow/pilot/run.sh "$sample" "$assay" "$i")
        printf '%s\t%s\t%s\t%s\n' "$id" "$assay" "$sample" "$i" >&3
        echo "$id $sample $assay"
    done
done
