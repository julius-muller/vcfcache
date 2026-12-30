#!/usr/bin/env bash
set -euo pipefail
umask 077
kit=$(cd "$(dirname "$0")" && pwd)
export PYTHONPATH="$kit${PYTHONPATH:+:$PYTHONPATH}"
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
trap 'printf "ERROR: build stopped at line %s. Check the preceding message; no success assumed.\n" "$LINENO" >&2' ERR
[[ $# == 2 ]] || fail "Usage: bash build.sh pilot|full /path/to/blueprint/vcfcache.bcf"
mode=$1
sites=$2
case "$mode" in
  pilot) regions=(-r chr22) ;;
  full) [[ -f pilot/plugin-check.ok ]] || fail "Run pilot first."
        sha256sum --status -c pilot/plugin-check.ok || fail "Settings changed: repeat the pilot in a fresh directory."
        regions=() ;;
  *) fail "Use pilot or full." ;;
esac
[[ -f "$sites" ]] || fail "Check the path to the original chr-prefixed GRCh37 sites."
[[ ! -e "$mode-root" && ! -e "$mode" ]] || fail "Output exists. Use a fresh directory and preserve prior runs."
echo "[$(date +%T)] Checking settings and local resources" >&2
fasta=$(python -c 'from common import main,settings; main(lambda: print(settings()["fasta"]))') || exit 1
bcftools index -s "$sites" | awk '$1=="chr22" {seen=1} END{exit !seen}' || fail "Expected indexed chr-prefixed sites including chr22."
mkdir "$mode"
for c in {1..22} X Y; do printf 'chr%s\t%s\n' "$c" "$c"; done > "$mode/map.tsv"
echo "[$(date +%T)] Renaming a copy of the $mode sites and checking REF" >&2
bcftools annotate "${regions[@]}" --rename-chrs "$mode/map.tsv" -Ob -W -o "$mode/sites.bcf" "$sites"
n=$(bcftools index -n "$mode/sites.bcf")
[[ $n -gt 0 ]] || fail "Empty blueprint."
bcftools index -s "$mode/sites.bcf" | awk '$1 !~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/ {exit 1}' || fail "Unexpected contig names."
bcftools norm -f "$fasta" -c e -Ou -o /dev/null "$mode/sites.bcf" || fail "REF check failed; verify GRCh37-lite, do not swap alleles."
vcfcache blueprint-init -i "$mode/sites.bcf" -o "$mode-root" -y params.yaml
python - "$mode" <<'PY'
from common import timed,main
from pathlib import Path
import sys
mode=sys.argv[1]
main(lambda: timed("Cache build",["vcfcache","cache-build","-d",mode+"-root","-n","vep115","-a","annotation.yaml","-y","params.yaml"],Path(mode)/"build.log"))
PY
cache="$mode-root/cache/vep115/vcfcache_annotated.bcf"
[[ "$(bcftools index -n "$cache")" -eq "$n" ]] || fail "VEP record count changed."
python "$kit/benchmark.py" check "$cache"
sha256sum annotation.yaml params.yaml > "$mode/plugin-check.ok"
echo "[$(date +%T)] SUCCESS: $mode cache and plugin check complete." >&2
