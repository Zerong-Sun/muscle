#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
v=wg128-narrow-dual-wide-center-motion-rank
set -- "$v" "$v-far8wide" "$v-roundmark" "$v-roundfar" "$v-roundgroup"
sh "$src/list.sh"
python3 "$src/verify_tiles.py" "$@" > tiles.txt
python3 "$here/audit_rounds.py" > audit_rounds.txt
python3 "$here/trace_rounds.py"
python3 "$here/stress_rounds.py"
python3 - "$src" <<'PY'
import sys
from pathlib import Path
import numpy as np
with np.load(Path(sys.argv[1]).parent/'results/v1/ns_stock_101.frames.npz') as a:
    for i,x in enumerate(a['x']):
        np.save(f'ns_stock_101_{25000*i}',x)
PY
python3 "$src/audit.py" "$@" > audit.txt
sh "$src/probe.sh"
for mode in events flags; do
    python3 "$src/bench.py" "$mode" "$@" > "$mode.txt"
done
python3 "$src/profile.py"
