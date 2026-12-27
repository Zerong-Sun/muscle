#!/bin/sh
# Run in the private build tree after build_shells.sh. Rebuild only the vector TU per variant.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
export inc="$pkg/include"
lib="$pkg/lib"
for which in indexed prune shells; do
    dir="audit_$which"
    mkdir -p "$dir"
    cp "$src/audit.cpp" "$dir/"
    cp src/CpuNonbondedForceVec4.cpp "$dir/probe.cpp"
    python3 - "$dir" <<'PY'
from pathlib import Path
import sys
d=Path(sys.argv[1])
f=d/'include/CpuNonbondedForceFvec.h'
t=f.read_text()
marker='        // Compute the interactions.'
assert t.count(marker)==1
t=t.replace("if (!any(include))","decision(any(include)); if (!any(include))")
assert 'decision(any(include))' in t
t=t.replace(marker,'''        for(int lane=0;lane<4;lane++) if(include[lane]) mark(blockAtom[lane],atom);
'''+marker)
f.write_text(t)
PY
    clang++ -O3 -std=c++17 -DNDEBUG -DOPENMM_CPU_BUILDING_SHARED_LIBRARY -D__ARM64__ -fno-strict-aliasing -I"$dir/include" -Ihilbert/include -Ijama/include -I"$inc" -I"$inc/openmm/reference" -include algorithm -include "$dir/audit.cpp" -c "$dir/probe.cpp" -o "$dir/obj/CpuNonbondedForceVec4.o"
    clang++ -dynamiclib -o "$dir/libOpenMMCPU.dylib" "$dir"/obj/*.o -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
    cp "$lib/plugins/libOpenMMPME.dylib" "$dir/"
done
clang++ -O3 -std=c++17 -dynamiclib "$src/truth.cpp" -o truth.dylib
