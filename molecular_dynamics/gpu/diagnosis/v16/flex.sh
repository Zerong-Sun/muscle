#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
python3 "$here/flex.py"
for d in . probe; do
  (
    if [ "$d" = probe ]; then
      cp gen/Flex.cpp probe/gen/
      export PROFILE_HEADER="$src/events.h"
    else unset PROFILE_HEADER; fi
    cd "$d"
    mkdir -p flexplugin
    sh "$src/build.sh" object gen/Flex.cpp
    mv obj/Flex.o flexplugin/
    clang++ -dynamiclib -o flexplugin/libOpenMMOpenCL.dylib flexplugin/Flex.o $(ls obj/*.o | grep -v CommonCalcNonbondedForce.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
  ) &
  if [ "$d" = . ]; then p1=$!; else p2=$!; fi
done
wait "$p1"
wait "$p2"
