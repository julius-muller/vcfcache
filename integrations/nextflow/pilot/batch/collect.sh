#!/usr/bin/env bash
# One-shot refresh. Exit 75 while active, nonzero on validation failure.
set -euo pipefail
umask 077
out=${1:?private local output directory}
run=${2:-nf07-batch-ae4a76c18-20261220}
[[ $run =~ ^[a-zA-Z0-9_-]+$ ]]
pilot=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
pending=0
for cluster in dev prod; do
    host=10.133.255.21
    if [[ $cluster == prod ]]; then host=10.133.241.128; fi
    # Export an allowlist only: no work directories, VCFs, symlinks or logs.
    root=/mnt/data/slurm-results/$run/batch
    # A specific output-only re-audit is allowed only by explicit opt-in.
    if [[ $cluster == dev && -n ${3:-} ]]; then
        [[ $3 =~ ^audit-[0-9]+-[0-9]+$ ]]
        mkdir -p "$out/dev"
        ssh -o BatchMode=yes -o ConnectTimeout=10 "ubuntu@$host" \
            "sudo -n -u appuser bash -c 'set -e
             cd $root/$3
             test -f OUTPUTS_VALIDATED
             grep -qx \"OUTPUTS_VALIDATED RESUME_FAILED\" status
             tar -cf - workflow.tsv samples.tsv tasks.tsv status *.trace elapsed_ns.tsv'" \
            | tar -xf - -C "$out/dev"
        echo "dev: output-only re-audit $3; resume FAILED"
        continue
    fi
    state=$(ssh -o BatchMode=yes -o ConnectTimeout=10 -o LogLevel=ERROR "ubuntu@$host" \
        "sudo -n -u appuser bash -c 'cd $root || exit 75
         latest=\$(ls -dt attempt-* | head -1)
         test -n \"\$latest\" || exit 75
         tail -1 \"\$latest/status\"'") || exit 75
    echo "$cluster: $state"
    if [[ $state == *FAILED* ]]; then exit 1; fi
    if [[ $state != *PASS ]]; then pending=1; continue; fi
    mkdir -p "$out/$cluster"
    ssh -o BatchMode=yes -o ConnectTimeout=10 -o LogLevel=ERROR "ubuntu@$host" \
        "sudo -n -u appuser bash -c 'set -e
         cd $root
         test -f PASS
         latest=\$(ls -dt attempt-* | head -1)
         cd \"\$latest\"
         tar -cf - workflow.tsv samples.tsv tasks.tsv status *.trace elapsed_ns.tsv'" \
        | tar -xf - -C "$out/$cluster"
done
if (( pending )); then exit 75; fi
Rscript --vanilla "$pilot/supplement.R" "$out" "$pilot/../evidence/paired.tsv"
