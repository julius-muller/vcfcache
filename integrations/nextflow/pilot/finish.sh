#!/usr/bin/env bash
# Run once after all campaign jobs terminate. Preserve partial reports on failure.
set -euo pipefail
base=${1:?worker-visible campaign directory}
cluster=${2:?dev or prod}
[[ $cluster == dev || $cluster == prod ]]
pilot=$base/integrations/nextflow/pilot
target=$base/report
python3 "$pilot/report.py" "$target" "$cluster=$base"
# Workers need only Python. collect.sh generates both clusters' plots locally.
if [[ $(wc -l < "$target/paired.tsv") -ne 23 ]]; then
    echo "Expected one validated control and 21 paired observations" >&2
    exit 1
fi
echo "Validated: $cluster"
cat "$target/summary.tsv"
