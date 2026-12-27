#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
lib="$pkg/lib"
python3 "$src/../../src/prepare.py" "$inc"
python3 "$src/probe.py"
clang++ -O3 -std=c++17 -fno-strict-aliasing -D__ARM64__ -I. -I"$inc" -I"$inc/openmm/cpu" -I"$inc/openmm/reference" screen.cpp -L"$lib" -L"$lib/plugins" -Wl,-rpath,"$lib" -Wl,-rpath,"$lib/plugins" -lOpenMMCPU -lOpenMM -o screen
clang++ -O3 -std=c++17 "$src/replay.cpp" -o replay
mkdir -p ommdata
./screen
./replay
