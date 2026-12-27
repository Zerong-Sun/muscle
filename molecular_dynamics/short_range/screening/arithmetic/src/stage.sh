#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc=$pkg/include
python3 "$src/../../../src/prepare.py" "$inc"
python3 "$src/stage.py"
clang++ -std=c++17 -O3 -DNDEBUG -D__ARM64__ -fno-strict-aliasing -Iinclude -I"$inc" -I"$inc/openmm/reference" stages.cpp -L"$pkg/lib" -Lordered -Wl,-rpath,"$pkg/lib" -Wl,-rpath,"$PWD/ordered" -lOpenMMCPU -lOpenMM -o stages
CHECK_ONLY=1 ./stages
python3 "$src/lane.py"
clang++ -std=c++17 -O3 -DNDEBUG -D__ARM64__ -fno-strict-aliasing -Iinclude -I"$inc" -I"$inc/openmm/reference" lane.cpp -L"$pkg/lib" -Lordered -Wl,-rpath,"$pkg/lib" -Wl,-rpath,"$PWD/ordered" -lOpenMMCPU -lOpenMM -o lanes
./lanes
python3 "$src/direct.py"
clang++ -std=c++17 -O3 -DNDEBUG -D__ARM64__ -fno-strict-aliasing -Iinclude -I"$inc" -I"$inc/openmm/reference" direct.cpp -L"$pkg/lib" -Lordered -Wl,-rpath,"$pkg/lib" -Wl,-rpath,"$PWD/ordered" -lOpenMMCPU -lOpenMM -o direct
CHECK_ONLY=1 ./direct
