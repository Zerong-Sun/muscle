#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
case "$1" in
  shared) generator=share; unit=SharedMesh ;;
  tuned) generator=tune; unit=TunedMesh ;;
  group) generator=group; unit=GroupMesh ;;
  *) exit 2 ;;
esac
dir="$1plugin"
python3 "$here/$generator.py"
for d in . probe; do
  (
    if [ "$d" = probe ]; then
      cp "gen/$unit.cpp" probe/gen/
      export PROFILE_HEADER="$src/events.h"
    else unset PROFILE_HEADER; fi
    cd "$d"
    mkdir -p "$dir"
    sh "$src/build.sh" object "gen/$unit.cpp"
    mv "obj/$unit.o" "$dir/"
    clang++ -dynamiclib -o "$dir/libOpenMMOpenCL.dylib" "$dir/$unit.o" $(ls obj/*.o | grep -v CommonCalcNonbondedForce.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
  ) &
  if [ "$d" = . ]; then p1=$!; else p2=$!; fi
done
wait "$p1"
wait "$p2"
