#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")"; pwd -P)
export inc="$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/include")')"
lib="$(dirname "$inc")/lib"
if [ "${1:-}" = object ]; then
  clang++ ${PROFILE_HEADER:+-include "$PROFILE_HEADER"} -std=c++17 -O3 -DNDEBUG -D__ARM64__ -Iomm/libraries/vkfft/include -DOPENMM_COMMON_BUILDING_SHARED_LIBRARY -DOPENMM_OPENCL_BUILDING_SHARED_LIBRARY -Wno-deprecated-declarations -fno-strict-aliasing -Igen -Iomm/platforms/opencl/include -Iomm/platforms/opencl/src -Iomm/platforms/common/include -Iomm/libraries/hilbert/include -Iomm/libraries/jama/include -Iomm/libraries/quern/include -I"$inc" -I"$inc/openmm/reference" -c "$2" -o "obj/$(basename "$2" .cpp).o"
  exit
fi
mkdir -p gen obj plugin
python3 "$src/generate.py"
for f in omm/platforms/opencl/src/*.cpp omm/platforms/common/src/*.cpp gen/*.cpp; do
  case "$f" in omm/*) [ ! -e "gen/$(basename "$f")" ] || continue ;; esac
  [ "obj/$(basename "$f" .cpp).o" -nt "$f" ] || echo "$f"
done | xargs -P 5 -n 1 sh "$src/build.sh" object
clang++ -dynamiclib -o plugin/libOpenMMOpenCL.dylib obj/*.o -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
