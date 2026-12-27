#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
ar="$src/../../arithmetic/src"
python3 "$src/hybrid.py"
sh "$src/build.sh" hybrid
sh "$src/asm.sh" hybrid
python3 "$src/isa.py"
OPENMM_CPU_THREADS=1 OPENMM_PLUGIN_DIR="$(pwd -P)/hybrid" python3 "$src/audit.py" hybrid
python3 "$src/compare.py"
python3 "$src/direct.py" --follow
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
clang++ -std=c++17 -O3 -DNDEBUG -D__ARM64__ -fno-strict-aliasing -Iinclude -I"$inc" -I"$inc/openmm/reference" direct.cpp -L"$pkg/lib" -Lcombo -Wl,-rpath,"$pkg/lib" -Wl,-rpath,"$PWD/combo" -lOpenMMCPU -lOpenMM -o direct
./direct
python3 "$src/extra_bench.py"
