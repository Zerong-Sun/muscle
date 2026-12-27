#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
for v in "$@";do
    cp "$v.h" include/CpuNonbondedForceFvec.h
    sh "$orig/link.sh" "$v" src/CpuNonbondedForceVec4.cpp
    OPENMM_PLUGIN_DIR="$PWD/$v" python3 "$orig/md.py" "verify_$v" 101 1000 250 4
done
