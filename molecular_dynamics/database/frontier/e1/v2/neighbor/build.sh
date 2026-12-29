#!/bin/sh
# Append to a completed isolated v1/build/build.sh workspace. Single compiler.
set -eu
here=$(cd "$(dirname "$0")" && pwd -P)
src=$(cd "$here/../../../../../gpu/src" && pwd -P)
export PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER
cd "$1"
shasum -a 256 -c "$here/../../v1/build/generated.sha256"
mkdir n02 n02probe
python3 "$here/patch.py"
for unit in N02 N02Probe Gather; do
    sh "$src/build.sh" object "gen/$unit.cpp"
    mv "obj/$unit.o" n02/
done
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
set -- n02/N02.o n02/Gather.o gatherplugin/ScaledCLInt.o gatherplugin/ScaledInt.o gatherplugin/ScaledContext.o
for f in obj/*.o; do
    case "$f" in
        obj/OpenCLNonbondedUtilities.o|obj/IntegrationUtilities.o|obj/OpenCLIntegrationUtilities.o|obj/ComputeContext.o|obj/OpenCLContext.o|obj/CommonCalcNonbondedForce.o) continue ;;
    esac
    set -- "$@" "$f"
done
clang++ -dynamiclib -o n02/libOpenMMOpenCL.dylib obj/OpenCLContext.o "$@" \
    -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
clang++ -dynamiclib -o n02probe/libOpenMMOpenCL.dylib n02/N02Probe.o "$@" \
    -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
shasum -a 256 gen/N02.cpp gen/N02Probe.cpp n02*/libOpenMMOpenCL.dylib > n02.sha256
cat n02.sha256
clang -fobjc-arc "$here/../../v1/thermal.m" -framework Foundation -framework IOKit -o n02thermal
