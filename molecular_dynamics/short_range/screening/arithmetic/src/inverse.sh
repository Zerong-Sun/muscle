#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
python3 "$src/inverse.py"
clang++ -std=c++17 -O3 -DNDEBUG -D__ARM64__ -fno-strict-aliasing -Iinclude -I"$inc" -I"$inc/openmm/reference" inverse.cpp -L"$pkg/lib" -Lordered -Wl,-rpath,"$pkg/lib" -Wl,-rpath,"$PWD/ordered" -lOpenMMCPU -lOpenMM -o inverse
./inverse
