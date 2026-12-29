#!/bin/sh
# Isolated CPU-only extension to the complete v1 build. Never patch the input.
set -eu
here=$(cd "$(dirname "$0")" && pwd -P)
v1=$(cd "$here/../../v1" && pwd -P)
md=$(cd "$v1/../../../.." && pwd -P)
v1build=$(cd "$1" && pwd -P)
mkdir "$2"
cd "$2"
root="$PWD"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR PYTHONOPTIMIZE PYTHONPATH
(cd "$v1build"; shasum -a 256 -c "$v1/build/generated.sha256"
  grep '  gen/CommonCalcNonbondedForce.cpp$' "$md/gpu/diagnosis/results/v14/build.sha256" | shasum -a 256 -c -)
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
export MESH_LIB="$v1build/bccmath.so"
src="$md/gpu/src"
compile() { sh "$src/build.sh" object "$1"; }
link_plugin() {
    name=$1
    shift
    clang++ -dynamiclib -o "$name/libOpenMMOpenCL.dylib" "$@" -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
}
mkdir obj q90 tileplugin
ln -s "$v1build/gen" gen
ln -s "$v1build/omm" omm
cp "$v1build/tileplugin/libOpenMMOpenCL.dylib" tileplugin/
compile gen/CommonCalcNonbondedForce.cpp
set --
for f in "$v1build"/obj/*.o; do
    case "$f" in */CommonCalcNonbondedForce.o) continue ;; esac
    set -- "$@" "$f"
done
link_plugin q90 obj/CommonCalcNonbondedForce.o "$@"
set --
for f in "$v1build"/obj/*.o; do
    case "$f" in
        */CommonCalcNonbondedForce.o|*/OpenCLNonbondedUtilities.o|*/IntegrationUtilities.o|*/OpenCLIntegrationUtilities.o|*/ComputeContext.o) continue ;;
    esac
    set -- "$@" "$f"
done
for z in 24 26; do
    for cutoff in 675 700; do
        name="z${z}_r${cutoff}"
        mkdir -p "$root/$name/rect" "$root/$name/obj"
        cd "$root/$name"
        ln -s "$v1build/gen" gen
        ln -s "$v1build/omm" omm
        PYTHONPATH="$v1/build/gpu" python3 - "$z" "$cutoff" <<'PY'
import sys
import generate
generate.ARMS["rect"] = ((32, 30, int(sys.argv[1])), int(sys.argv[2])/1000)
generate.generate("rect")
PY
        python3 "$v1/build/gpu/gather2/generate.py"
        compile rect/List.cpp
        compile testg/TestMesh.cpp
        link_plugin . obj/TestMesh.o obj/List.o "$v1build"/gatherplugin/ScaledCLInt.o \
            "$v1build"/gatherplugin/ScaledContext.o "$v1build"/gatherplugin/ScaledInt.o "$@"
        cp rect/green.bin .
    done
done
cd "$root"
cmp z24_r700/rect/List.cpp "$v1build/rect/List.cpp"
cmp z24_r700/green.bin "$v1build/rect/green.bin"
cmp z24_r700/testg/TestMesh.cpp "$v1build/testg/TestMesh.cpp"
shasum -a 256 */libOpenMMOpenCL.dylib z*/green.bin z*/testg/TestMesh.cpp z*/rect/List.cpp > build.sha256
cat build.sha256
