#!/bin/sh
set -eu
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
for v in ordered combo nr1; do
    mkdir -p "asm/$v"
    cp "$v.h" "asm/$v/CpuNonbondedForceFvec.h"
    clang++ -S -std=c++17 -O3 -DNDEBUG -DOPENMM_CPU_BUILDING_SHARED_LIBRARY -D__ARM64__ -fno-strict-aliasing -I"asm/$v" -Iinclude -Ihilbert/include -Ijama/include -I"$inc" -I"$inc/openmm/reference" src/CpuNonbondedForceVec4.cpp -o "asm/$v.s"
done
