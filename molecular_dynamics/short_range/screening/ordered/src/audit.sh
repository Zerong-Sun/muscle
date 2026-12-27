#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
export OPENMM_CPU_THREADS=1
for which in fixed ordered; do
    python3 "$src/instrument.py" "$which"
    cp "$which.cpp" src/CpuNeighborList.cpp
    sh "$src/link.sh" "audit_$which" src/CpuNonbondedForceVec4.cpp src/CpuNeighborList.cpp
    OPENMM_PLUGIN_DIR="$PWD/audit_$which" python3 "$src/audit.py" "$which"
done
cp ordered.h include/CpuNonbondedForceFvec.h
