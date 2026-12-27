#!/bin/sh
# Run in a fresh scratch directory. Does not install or overwrite plugins.
set -eu
rev=b399af4725573963b46d6c1083fdcf7a37615857
pkg=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs")')
inc="$pkg/include"
lib="$pkg/lib"
test -f omm.tar.gz || curl -fsSL --retry 2 "https://codeload.github.com/openmm/openmm/tar.gz/$rev" -o omm.tar.gz
tar xzf omm.tar.gz --strip-components 3 "openmm-$rev/platforms/cpu"
tar xzf omm.tar.gz --strip-components 2 "openmm-$rev/libraries/hilbert" "openmm-$rev/libraries/jama"
cmp include/CpuNonbondedForceFvec.h "$inc/openmm/cpu/CpuNonbondedForceFvec.h"
mkdir -p control indexed change obj
cat >compile.sh <<'EOF'
#!/bin/sh
set -eu
clang++ -std=c++17 -O3 -DNDEBUG -DOPENMM_CPU_BUILDING_SHARED_LIBRARY -D__ARM64__ -fno-strict-aliasing -Iinclude -Ihilbert/include -Ijama/include -I"$inc" -I"$inc/openmm/reference" -c "$1" -o "obj/$(basename "$1" .cpp).o"
EOF
export inc
printf "%s\n" src/*.cpp hilbert/src/*.cpp | xargs -P 4 -n 1 sh compile.sh
link_plugin() {
    clang++ -dynamiclib -o "$1/libOpenMMCPU.dylib" obj/*.o -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
    cp "$lib/plugins/libOpenMMPME.dylib" "$1/"
}
link_plugin control
# Preserve the dense iterator. This experiment targets the regular cutoff neighbor list.
python3 - <<'PY'
from pathlib import Path
p=Path('include/CpuNeighborList.h')
p.write_text(p.read_text().replace('int getNumBlocks() const;', 'bool isDense() const { return dense; }\n    int getNumBlocks() const;'))
p=Path('include/CpuNonbondedForceFvec.h')
s=p.read_text().replace('while (neighbors.next()) {','''const bool direct = !neighborList->isDense();
    const auto* ids = direct ? &neighborList->getBlockNeighbors(blockIndex) : nullptr;
    const auto* masks = direct ? &neighborList->getBlockExclusions(blockIndex) : nullptr;
    for (size_t off=0; direct ? off<ids->size() : neighbors.next(); ++off) {''')
s=s.replace('int atom = neighbors.getNeighbor();','int atom = direct ? (*ids)[off] : neighbors.getNeighbor();')
s=s.replace('~neighbors.getExclusions()', '~(direct ? (*masks)[off] : neighbors.getExclusions())')
assert 'direct ? (*masks)' in s
p.write_text(s)
PY
printf "%s\n" src/*.cpp | xargs -P 4 -n 1 sh compile.sh
link_plugin indexed
