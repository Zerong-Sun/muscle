#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
mkdir -p archive
python3 - <<'PY'
from pathlib import Path
p=Path('include/CpuNonbondedForceFvec.h')
s=Path('ordered.h').read_text()
a='    const auto& keys=neighborList->packedKeys(blockIndex);'
assert s.count(a)==1
p.write_text(s.replace(a,a+'''
    if (blockIndex>=2217) std::abort();
    auto& m=perBlock[blockIndex].m;
    for (auto& c:m) c=0;
    m[0]=keys.size(); m[1]=keys.capacity()*4;
'''))
PY
python3 "$src/trace.py"
sh "$orig/link.sh" trace_ordered src/CpuNonbondedForceVec4.cpp src/CpuNonbondedForce.cpp
OPENMM_CPU_THREADS=4 OPENMM_PLUGIN_DIR="$PWD/trace_ordered" python3 "$orig/md.py" verify_trace_ordered 101 1000 250 4 2>ordered.trace
echo 'call,outer_groups,outer_bytes,active_groups,tested_groups,scanned_groups,view_bytes,rebuilt_groups,valid_lanes' > archive/trace_ordered.csv
awk -F, '/^G,/ {sub(/^G/,i+0);print;i++}' ordered.trace >> archive/trace_ordered.csv
