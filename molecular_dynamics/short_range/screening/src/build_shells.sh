#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
export inc="$pkg/include"
lib="$pkg/lib"
python3 "$src/shells.py"
mkdir -p shells trace_shells
link_probe(){
    clang++ -dynamiclib -o "$1/libOpenMMCPU.dylib" obj/*.o -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
    cp "$lib/plugins/libOpenMMPME.dylib" "$1/"
}
printf "%s\n" src/*.cpp | xargs -P 3 -n 1 sh compile.sh
link_probe shells
mkdir -p audit_shells
cp -R obj include audit_shells/
printf "%s\n" src/*.cpp | xargs -P 3 -n 1 sh traced.sh
link_probe trace_shells
