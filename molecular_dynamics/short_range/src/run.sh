#!/bin/sh
# Run in a new scratch directory on Apple Silicon with the pinned v1 environment.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
lib="$pkg/lib"
python3 "$src/prepare.py" "$inc"
cpp="$src/kernel.cpp"
if [ "${1:-}" = extra ]; then
    python3 "$src/extra.py"
    cpp=extra.cpp
fi
clang++ -O3 -std=c++17 -fno-strict-aliasing -D__ARM64__ -I. -I"$inc" -I"$inc/openmm/cpu" -I"$inc/openmm/reference" "$cpp" -L"$lib" -L"$lib/plugins" -Wl,-rpath,"$lib" -Wl,-rpath,"$lib/plugins" -lOpenMMCPU -lOpenMM -o probe
mkdir -p ommdata
./probe
