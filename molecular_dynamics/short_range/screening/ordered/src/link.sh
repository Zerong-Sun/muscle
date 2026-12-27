#!/bin/sh
set -eu
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
export inc="$pkg/include"
lib="$pkg/lib"
variant=$1
shift
mkdir -p "$variant"
printf "%s\n" "$@" | xargs -P 3 -n 1 sh compile.sh
clang++ -dynamiclib -o "$variant/libOpenMMCPU.dylib" obj/*.o -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
cp "$lib/plugins/libOpenMMPME.dylib" "$variant/"
