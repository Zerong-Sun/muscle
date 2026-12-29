#!/bin/sh
# Scratch-only, separate plugin for synthetic two-charge sweeps. No change to kernels.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
mkdir -p pair probe/plugin
sed 's/tagged != 5522/tagged != 0/' gen/CommonCalcNonbondedForce.cpp > pair/isolated.cpp
sh "$src/build.sh" object pair/isolated.cpp
mv obj/isolated.o pair/
clang++ -dynamiclib -o pair/libOpenMMOpenCL.dylib pair/isolated.o $(ls obj/*.o | grep -v CommonCalcNonbondedForce.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
cd probe
[ -e omm ] || ln -s ../omm .
mkdir -p gen
cp ../gen/* gen/
export PROFILE_HEADER="$src/events.h"
for f in CommonCalcNonbondedForce ComputeContext OpenCLNonbondedUtilities; do
    sh "$src/build.sh" object gen/$f.cpp
done
clang++ -dynamiclib -o plugin/libOpenMMOpenCL.dylib obj/*.o -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
