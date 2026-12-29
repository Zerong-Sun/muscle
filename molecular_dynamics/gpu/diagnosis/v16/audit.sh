#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
python3 "$here/audit.py"
mkdir -p auditplugin
sh "$src/build.sh" object gen/Audit.cpp
mv obj/Audit.o auditplugin/
clang++ -dynamiclib -o auditplugin/libOpenMMOpenCL.dylib auditplugin/Audit.o $(ls obj/*.o | grep -v CommonCalcNonbondedForce.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
