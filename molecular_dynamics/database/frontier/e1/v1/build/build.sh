#!/bin/sh
# CPU-only subset of the tracked V16 build, followed by the fixed E1 loop path.
# Usage: sh build.sh NEW_DIRECTORY [OPENMM_SOURCE_TARBALL]
set -eu
here=$(cd "$(dirname "$0")" && pwd -P)
md=$(cd "$here/../../../../.." && pwd -P)
src="$md/gpu/src"
diag="$md/gpu/diagnosis"
rev=b399af4725573963b46d6c1083fdcf7a37615857
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR PYTHONOPTIMIZE PYTHONPATH
if [ "$#" -lt 1 ] || [ "$#" -gt 2 ]; then
    echo "Usage: sh build.sh NEW_DIRECTORY [OPENMM_SOURCE_TARBALL]" >&2
    exit 2
fi
test "$(python3 -c 'import openmm; print(openmm.version.git_revision)')" = "$rev"
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
(cd "$here"; shasum -a 256 -c sources.sha256)
mkdir "$1"
if [ "$#" = 2 ]; then
    cp "$2" "$1/omm.tar.gz"
else
    curl -fsSL --retry 2 "https://codeload.github.com/openmm/openmm/tar.gz/$rev" -o "$1/omm.tar.gz"
fi
cd "$1"
echo 'ed6496c2a9a351529e573fbb568483266588066695249eb01a2cf74ecc79ea7a  omm.tar.gz' | shasum -a 256 -c -
mkdir omm obj gen tileplugin gatherplugin rect
tar -xf omm.tar.gz -C omm --strip-components=1 '*/platforms/opencl' '*/platforms/common' '*/libraries/*/include' '*/docs-source/licenses'
# Generate once before compiling. Do not launch GPU preflight or instrumented builds.
python3 "$src/generate.py"
python3 "$diag/v13/patch.py"
python3 "$diag/v14/mesh.py"
python3 "$diag/v14/fast.py"
python3 "$diag/v16/deposit.py"
python3 "$here/v17/generate17.py"
mesh="$here/mesh"
export MESH_LIB="$PWD/bccmath.so"
c++ -O3 -std=c++17 -shared -fPIC "$mesh/replay.cpp" "$mesh/upstream/prolate.cpp" "$mesh/upstream/log.cpp" -o "$MESH_LIB"
python3 "$here/gpu/generate.py" rect
python3 "$here/gpu/gather2/generate.py"
shasum -a 256 -c "$here/generated.sha256"
cmp rect/green.bin testg/green.bin
for f in omm/platforms/opencl/src/*.cpp omm/platforms/common/src/*.cpp gen/*.cpp; do
    case "$f" in
        omm/*) [ ! -e "gen/$(basename "$f")" ] || continue ;;
        gen/Gather.cpp|gen/FastMesh.cpp|gen/Scaled*.cpp|gen/CommonCalcNonbondedForce.cpp) continue ;;
    esac
    sh "$src/build.sh" object "$f"
done
mv obj/Deposit.o tileplugin/
clang++ -dynamiclib -o tileplugin/libOpenMMOpenCL.dylib tileplugin/Deposit.o obj/*.o \
    -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
for u in ScaledCLInt ScaledContext ScaledInt; do
    sh "$src/build.sh" object "gen/$u.cpp"
    mv "obj/$u.o" gatherplugin/
done
sh "$src/build.sh" object rect/List.cpp
mv obj/List.o rect/
sh "$src/build.sh" object testg/TestMesh.cpp
mv obj/TestMesh.o testg/
set --
for f in obj/*.o; do
    case "$f" in
        obj/OpenCLNonbondedUtilities.o|obj/IntegrationUtilities.o|obj/OpenCLIntegrationUtilities.o|obj/ComputeContext.o) continue ;;
    esac
    set -- "$@" "$f"
done
clang++ -dynamiclib -o testg/libOpenMMOpenCL.dylib testg/TestMesh.o rect/List.o \
    gatherplugin/ScaledCLInt.o gatherplugin/ScaledContext.o gatherplugin/ScaledInt.o "$@" \
    -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
shasum -a 256 tileplugin/libOpenMMOpenCL.dylib testg/libOpenMMOpenCL.dylib > plugins.sha256
cat plugins.sha256
if ! cmp -s plugins.sha256 "$here/measured.sha256"; then
    echo "Different binary hashes. Check Clang, SDK, OpenMM rpath and build records before comparing runs." >&2
fi
