#!/usr/bin/env bash
# Replay only merge on worker-local scratch, including staging and copy back.
set -euo pipefail
base=$PWD
tool=$1
[[ $tool == fastvep || $tool == veprs ]]
original=$base/rust-$tool-$2
test "$(hostname)" = "$(cat "$original/worker.txt")"
work=$(mktemp -d /mnt/data/tmp/nf07-merge.XXXXXXXX)
result=$base/merge-$SLURM_JOB_ID
mkdir "$result"
cd "$work"
echo "$work"
start=$(date +%s%N)
# The lookup directory is also a symlink inside the merge work directory.
bundle=$(find "$original/cached/work" -type d -name lookup)
cp -r "$bundle" lookup
cp "$original"/cached/work/*/*/direct.vcf.gz .
staged=$(date +%s%N)
apptainer exec -B /mnt/data:/mnt/data -B /results:/results "$base/release07.sif" \
    vcfcache merge -d lookup -i direct.vcf.gz -o replay.vcf.gz --threads 8
merged=$(date +%s%N)
cp replay.vcf.gz* "$result/"
end=$(date +%s%N)
printf 'stage_ns\t%s\nmerge_ns\t%s\nreturn_ns\t%s\n' "$((staged-start))" "$((merged-staged))" "$((end-merged))" | tee "$result/times.tsv"
test "$(bcftools index -n "$result/replay.vcf.gz")" = 74215
for file in "$result/replay.vcf.gz" "$original/cached/published/exome.$tool.vcf.gz"; do
    bcftools view -H "$file" | sha256sum
done | tee "$result/records.sha256"
test "$(sort -u "$result/records.sha256" | wc -l)" = 1
echo PASS
