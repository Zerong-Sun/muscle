#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
python3 "$src/../../../src/prepare.py" "$inc"
python3 "$src/../../arithmetic/src/stage.py"
python3 "$src/fit.py"
python3 "$src/direct.py"
clang++ -std=c++17 -O3 -DNDEBUG -D__ARM64__ -fno-strict-aliasing -Iinclude -I"$inc" -I"$inc/openmm/reference" direct.cpp -L"$pkg/lib" -Lcombo -Wl,-rpath,"$pkg/lib" -Wl,-rpath,"$PWD/combo" -lOpenMMCPU -lOpenMM -o direct
