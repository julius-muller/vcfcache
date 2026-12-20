#!/usr/bin/env bash
# Audit a completed pair from work directories, never from republished results.
set -euo pipefail
pilot=$PWD/integrations/nextflow/pilot/batch
PY=/results/deployment/vcfcache-native-pilot-20261023c/.venv/bin/python
[[ $1 == dev || $1 == prod ]]
[[ $2 =~ ^[0-9]+$ ]]
(cd "$PWD" && grep -v '  /mnt/data/' versions.sha256 | sha256sum -c --quiet -)
cd batch
log=$PWD/audit-$2-$SLURM_JOB_ID
mkdir "$log"
cp "attempt-$2/"*.trace "attempt-$2/elapsed_ns.tsv" "$log/"
status=0
"$PY" "$pilot/check.py" ../batch.tsv "$log" "$1" || status=$?
test -f "$log/OUTPUTS_VALIDATED"
"$PY" "$pilot/report.py" "$log" "$1"
if ((status)); then
    echo "OUTPUTS_VALIDATED RESUME_FAILED" | tee "$log/status"
else
    echo PASS | tee "$log/status"
fi
exit "$status"
