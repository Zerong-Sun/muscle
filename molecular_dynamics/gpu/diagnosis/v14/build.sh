#!/bin/sh
# Run only in a fresh V13 setup directory after its preflight.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
test -f preflight.log
cp "$here"/../results/v10/initial_?0?.npz .
python3 "$here/mesh.py"
for d in . probe; do
  (
    if [ "$d" = probe ]; then
      cp gen/CommonCalcNonbondedForce.cpp probe/gen/
      export PROFILE_HEADER="$src/events.h"
    else unset PROFILE_HEADER; fi
    cd "$d"
    mkdir -p v14plugin
    sh "$src/build.sh" object gen/CommonCalcNonbondedForce.cpp
    clang++ -dynamiclib -o v14plugin/libOpenMMOpenCL.dylib obj/*.o -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
  ) &
  if [ "$d" = . ]; then p1=$!; else p2=$!; fi
done
wait "$p1"
wait "$p2"
