#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
gpu=$(cd "$here/../..";pwd -P)
src=$gpu/src
v=wg128-narrow-dual-wide-center-motion-rank
test=$v-tierfusel
for mode in events flags; do
    python3 "$src/bench.py" "$mode" "$test" "${test}all"
done
python3 "$src/profile.py"
python3 "$src/verify_tiles.py" "$v" "$v-tier" "$v-tierlong" "$v-tiershort" "$v-tierall" "$v-tierfuse" "$test" "${test}all"
python3 - "$gpu" <<'PY'
import sys
import numpy as np
for i,x in enumerate(np.load(sys.argv[1]+'/results/v1/ns_stock_101.frames.npz')['x']):
    np.save(f'ns_stock_101_{25000*i}',x)
PY
python3 "$src/audit.py" "$v" "$test" "${test}all"
sh "$here/probe.sh" build
for mode in tier tierall; do
    mkdir -p "$mode/diagnosis"
    (
        cd "$mode"
        ln -s ../../diagnosis/libOpenMMOpenCL.dylib diagnosis/
        for f in ../*.top ../*.itp ../warm.gro; do ln -s "$f" .; done
        if [ "$mode" = tierall ]; then test=${test}all; fi
        SAMPLE_VARIANT=$test python3 "$here/sample.py" windows
    )
done
python3 "$here/tier_audit.py"
clang++ -std=c++17 -O3 -DTIERS "$here/count.cpp" -o diagnosis/tier_count
diagnosis/tier_count tier/diagnosis/windows_*/*.bin >tier_coverage.csv
clang++ -O3 -std=c++17 "$here/deltas.cpp" -o deltas
./deltas diagnosis --local >local.csv
python3 "$here/test_deltas.py" --device
