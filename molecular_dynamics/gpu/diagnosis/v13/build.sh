#!/bin/sh
# Start in a scratch directory prepared by gpu/src/prepare.sh.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
unset PROFILE_HEADER
# The scratch tree must contain a current, complete baseline build.
# In particular, a generated source file alone cannot certify an older object.
for flag in MD_SYNC MD_POLISH_TIGHT; do
    strings plugin/libOpenMMOpenCL.dylib | grep -qx "$flag" || {
        echo "Missing $flag. Build in a fresh directory with prepare.sh." >&2
        exit 1
    }
done
python3 "$src/generate.py"

python3 "$here/patch.py"
sh "$src/build.sh" object gen/CommonCalcNonbondedForce.cpp &
pid=$!
sh "$src/build.sh" object gen/OpenCLNonbondedUtilities.cpp
wait "$pid"
sh "$src/build.sh" object gen/ComputeContext.cpp
clang++ -dynamiclib -o plugin/libOpenMMOpenCL.dylib obj/*.o -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
sh "$src/build.sh" object list/checked.cpp
mv obj/checked.o list/
clang++ -dynamiclib -o list/libOpenMMOpenCL.dylib list/checked.o $(ls obj/*.o | grep -v OpenCLNonbondedUtilities.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
