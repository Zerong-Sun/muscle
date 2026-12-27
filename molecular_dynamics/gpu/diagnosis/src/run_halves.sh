#!/bin/sh
# From molecular_dynamics: sh gpu/diagnosis/src/run_halves.sh [pinned-openmm.tar.gz]
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
gpu=$(cd "$here/../..";pwd -P)
src=$gpu/src
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER SAMPLE_VARIANT DUMP_VELOCITY
v=wg128-narrow-dual-wide-center-motion-rank
if [ "${1:-}" = --after-timing ]; then
    test -f halves.csv && test -f gen/OpenCLNonbondedUtilities.cpp
    sh "$src/probe.sh"
    sh "$src/list.sh"
else
    work=$(mktemp -d)
    echo "Scratch directory $work"
    cd "$work"
    sh "$src/prepare.sh" "$@"
    python3 "$src/bench.py" halves 5000 8 "$v" "$v-splitall" "$v-split16" "$v-packed16" > halves.txt
fi
python3 "$here/confirm_halves.py"
python3 "$here/confirm_halves.py" --repeat
sh "$src/host.sh" > host.txt
python3 "$src/system.py"
for mode in events flags; do
    python3 "$src/bench.py" "$mode" "$v" "$v-splitall" "$v-split16" "$v-packed16"
done
python3 "$src/profile.py"
python3 "$src/verify_tiles.py" "$v" "$v-splitall" "$v-split16" "$v-packed16"
python3 - "$gpu" <<'PY'
import sys
import numpy as np
for i,x in enumerate(np.load(sys.argv[1]+'/results/v1/ns_stock_101.frames.npz')['x']):
    np.save(f'ns_stock_101_{25000*i}',x)
PY
python3 "$src/audit.py" "$v" "$v-splitall" "$v-split16" "$v-packed16"
python3 "$here/compare_forces.py"
sh "$here/probe.sh" halves
python3 "$here/archive_halves.py" results
python3 "$here/check_halves.py" results
echo "Output $PWD/results"
