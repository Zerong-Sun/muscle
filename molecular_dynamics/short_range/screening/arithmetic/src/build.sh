#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
ord="$src/../../ordered/src"
export OPENMM_CPU_THREADS=4
for v in "$@"; do
    python3 "$src/kernel.py" "$v"
    cp include/CpuNonbondedForceFvec.h "$v.h"
    sh "$ord/link.sh" "$v" src/CpuNonbondedForceVec4.cpp
    OPENMM_PLUGIN_DIR="$PWD/$v" python3 "$ord/md.py" "verify_$v" 101 1000 250 4
    case "$v" in nr1|nr1only) ;; *) cmp archive/verify_ordered.csv "archive/verify_$v.csv" ;; esac
done
