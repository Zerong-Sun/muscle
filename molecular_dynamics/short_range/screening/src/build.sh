#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
export inc="$pkg/include"
lib="$pkg/lib"
mkdir -p audit_indexed
cp -R obj include audit_indexed/
python3 "$src/patch.py"
mkdir -p prune trace
printf "%s\n" src/*.cpp | xargs -P 3 -n 1 sh compile.sh
link_probe(){
    clang++ -dynamiclib -o "$1/libOpenMMCPU.dylib" obj/*.o -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
    cp "$lib/plugins/libOpenMMPME.dylib" "$1/"
}
link_probe prune
mkdir -p audit_prune
cp -R obj include audit_prune/
# The instrumented build is only used for counts. Recompile all source files for a consistent layout.
sed 's/-DNDEBUG/-DNDEBUG -DNB_TRACE/' compile.sh > traced.sh
printf "%s\n" src/*.cpp | xargs -P 3 -n 1 sh traced.sh
link_probe trace
