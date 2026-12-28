#!/bin/sh
# Run inside the scratch build after all timing batches, with the same environment.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
v=wg128-narrow-dual-wide-center-motion-rank
set -- "$v" "$v-far8" "$v-far8wide" "$v-far8mask" "$v-far8-early"
sh "$src/list.sh"
python3 "$src/verify_tiles.py" "$@" > tiles.txt
python3 - "$src" <<'PY'
import sys
from pathlib import Path
import numpy as np
with np.load(Path(sys.argv[1]).parent/'results/v1/ns_stock_101.frames.npz') as a:
    for i,x in enumerate(a['x']):
        np.save(f'ns_stock_101_{25000*i}',x)
PY
python3 "$src/audit.py" "$@" > audit.txt
python3 - "$@" <<'PY'
import sys, csv, hashlib
import numpy as np
def digest(f):
    return hashlib.sha256(f.tobytes()).hexdigest()

with np.load(sys.argv[1]+'.npz') as base, open('force_pairs.csv','x') as out:
    w=csv.writer(out)
    w.writerow('variant ps force_sha256 base_sha256 rel_l2 max_delta_kJ_mol_nm changed_components energy_kJ_mol base_kJ_mol'.split())
    f0=base['force']
    for v in sys.argv[2:]:
        with np.load(v+'.npz') as data:
            for i,f in enumerate(data['force']):
                delta=f-f0[i]
                w.writerow([v,i*50,digest(f),digest(f0[i]),np.linalg.norm(delta)/np.linalg.norm(f0[i]),
                            np.abs(delta).max(),np.count_nonzero(delta),data['energy'][i],base['energy'][i]])
PY
for mode in events flags; do
    python3 "$src/bench.py" "$mode" "$@" > "$mode.txt"
done
python3 "$src/profile.py"
python3 "$here/interleave_split.py"
