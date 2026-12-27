#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
for v in "$@"; do
    python3 "$src/kernel.py" "$v"
    sh "$orig/link.sh" "$v" src/CpuNonbondedForceVec4.cpp
    OPENMM_PLUGIN_DIR="$PWD/$v" OPENMM_CPU_THREADS=4 python3 "$orig/md.py" "verify_$v" 101 1000 250 4
    cmp "archive/verify_$v.csv" archive/verify_ordered.csv
done
