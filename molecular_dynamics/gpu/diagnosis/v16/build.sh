#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
python3 "$here/deposit.py"
for d in . probe; do
  (
    if [ "$d" = probe ]; then
      cp gen/Deposit.cpp probe/gen/
      export PROFILE_HEADER="$src/events.h"
    else unset PROFILE_HEADER; fi
    cd "$d"
    mkdir -p tileplugin
    sh "$src/build.sh" object gen/Deposit.cpp
    mv obj/Deposit.o tileplugin/
    clang++ -dynamiclib -o tileplugin/libOpenMMOpenCL.dylib tileplugin/Deposit.o $(ls obj/*.o | grep -v CommonCalcNonbondedForce.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
  ) &
  if [ "$d" = . ]; then p1=$!; else p2=$!; fi
done
wait "$p1"
wait "$p2"
