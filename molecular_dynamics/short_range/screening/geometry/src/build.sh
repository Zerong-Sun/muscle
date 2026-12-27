#!/bin/sh
# Run after ordered/src/build.sh. The view changes the neighbor-list layout.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
export OPENMM_CPU_THREADS=4
OPENMM_PLUGIN_DIR="$PWD/ordered" python3 "$orig/md.py" verify_ordered 101 1000 250 4
python3 "$src/geometry.py"
cp src/CpuNeighborList.cpp exact.cpp
python3 "$src/kernel.py" simd
sh "$orig/link.sh" simd src/*.cpp
OPENMM_PLUGIN_DIR="$PWD/simd" python3 "$orig/md.py" verify_simd 101 1000 250 4
cmp archive/verify_ordered.csv archive/verify_simd.csv
sh "$src/variants.sh" scalar stream wide scratch plain
python3 "$src/reuse.py"
cp src/CpuNeighborList.cpp reuse.cpp
python3 "$src/kernel.py" reuse
sh "$orig/link.sh" reuse src/CpuNeighborList.cpp src/CpuNonbondedForceVec4.cpp
OPENMM_PLUGIN_DIR="$PWD/reuse" python3 "$orig/md.py" verify_reuse 101 1000 250 4
cmp archive/verify_ordered.csv archive/verify_reuse.csv
sh "$src/variants.sh" block
