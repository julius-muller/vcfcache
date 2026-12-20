#!/usr/bin/env bash
# Identical VCF stream for the two cached paths; no data from the cache
# or from the original sample is read here except the input on stdin.
set -euo pipefail
tool=$1 assay=$2 cached=$3
pilot=$(cd "$(dirname "$0")/.." && pwd)
campaign=$pilot/../../../benchmarks/campaign
STACK=full
case $tool in
    fastvep|veprs)
        # Standard width for dense direct input and small single-panel inputs.
        if [[ $assay == panel ]]; then cached=false; fi
        exec bash "$pilot/rust/annotate.sh" "$tool" - 8 "$cached" ;;
    vep116)
        R=/mnt/data/tmp/vep116-mission
        CU=$R/custom T=$R/tables VDIR=$R/vepdir FORKS=8
        source "$campaign/vep116_stack.sh"
        $VEP $VFLAGS -i STDIN -o STDOUT ;;
    snpeff)
        export LC_ALL=C.UTF-8
        CU=/mnt/data/tmp/snpeff-mission/src
        T=$CU ERR=/dev/stderr
        source "$campaign/snpeff_stack.sh"
        # Fixed commands and paths from the trusted, versioned campaign stack.
        eval "$SPIPE" ;;
    *) exit 2 ;;
esac
