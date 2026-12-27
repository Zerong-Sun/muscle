#!/bin/sh
# Run only inside the private indexed build tree from short_range/src/build_plugins.sh.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
test -d indexed
cp include/CpuNonbondedForceFvec.h fixed.h
cp src/CpuNeighborList.cpp fixed.cpp
python3 "$src/fixed.py"
sh "$src/link.sh" fixed src/CpuNonbondedForce.cpp
python3 "$src/ordered.py"
cp src/CpuNeighborList.cpp ordered.cpp
for label in ordered packed; do
    cp "$label.h" include/CpuNonbondedForceFvec.h
    sh "$src/link.sh" "$label" src/CpuNeighborList.cpp src/CpuNonbondedForceVec4.cpp
done
cp ordered.h include/CpuNonbondedForceFvec.h
