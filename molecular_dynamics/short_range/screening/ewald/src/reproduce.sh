#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
ar="$src/../../arithmetic/src"
root=$(cd "$src/../../../.." && pwd)
export OPENMM_CPU_THREADS=4 GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR CHECK_ONLY PILOT
work=$(mktemp -d)
echo "Working in $work"
cd "$work"
mkdir archive
cp "$root"/data/v1/* .
shasum -a 256 -c SHA256SUMS
sh "$root/short_range/src/build_plugins.sh"
sh "$orig/build.sh"
python3 "$ar/kernel.py" combo
cp include/CpuNonbondedForceFvec.h combo.h
sh "$src/build.sh" combo
cmp archive/verify_combo.csv "$ar/../results/v1/verify_combo.csv"
sh "$src/direct.sh"
set -- plain horner split quad short deep lane fast square dual compact ratio tabledual pack half joint tight
sh "$src/build.sh" "$@"
sh "$src/asm.sh" combo "$@"
python3 "$src/isa.py"
python3 "$src/reference.py"
cp ref.h include/CpuNonbondedForceFvec.h
sh "$orig/link.sh" ref src/CpuNonbondedForceVec4.cpp
sh "$src/accuracy.sh"
sh "$src/replay.sh"
python3 "$src/audit.py"
python3 "$src/separation.py"
for v in dual compact joint; do sh "$ar/long.sh" "$v"; done
./direct
python3 "$src/bench.py"
./replay
sh "$src/extra.sh"
for v in ratio hybrid; do sh "$ar/long.sh" "$v"; done
python3 "$src/collect.py" results
python3 "$src/check.py" results
