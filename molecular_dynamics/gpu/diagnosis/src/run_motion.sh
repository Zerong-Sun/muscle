#!/bin/sh
# Isolated build. The optional argument is the pinned OpenMM source archive.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
gpu=$(cd "$here/../..";pwd -P)
src=$gpu/src
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER SAMPLE_VARIANT
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
v=wg128-narrow-dual-wide-center
test="$v-motion-rank"
python3 "$src/bench.py" motion_bench 5000 6 stock "$v" "$v-motion" "$v-rank" "$test"
for mode in events flags; do
    python3 "$src/bench.py" "$mode" "$v" "$v-rank" "$v-motion" "$test"
done
python3 "$src/profile.py"
python3 "$src/verify_tiles.py" "$v-rank" "$v-motion" "$test"
python3 - "$gpu" <<'PY'
import sys
import numpy as np
for i,x in enumerate(np.load(sys.argv[1]+'/results/v1/ns_stock_101.frames.npz')['x']):
    np.save(f'ns_stock_101_{25000*i}',x)
PY
python3 "$src/audit.py" "$v" "$v-rank" "$test"
sh "$here/probe.sh" motion
for program in windows predict; do
    clang++ -O3 -std=c++17 "$here/$program.cpp" -o "$program"
    ./"$program" > "$program.csv"
done
cmp windows.csv "$here/../results/v1/windows.csv"
python3 "$here/rigid.py"
python3 "$here/save_sample.py"
python3 "$here/check_sample.py" . --device
python3 "$here/stability.py"
mkdir ns
(
    cd ns
    for f in ../plugin ../*.top ../*.itp ../warm.gro ../constraints.csv ../initial_*.npz; do ln -s "$f" .; done
    PYTHONPATH="$src" python3 - "$test" "$here/stability.py" <<'PY'
import sys,subprocess
from bench import env
v,path=sys.argv[1:]
for seed in ('101','202'):
    subprocess.run([sys.executable,path,seed,v,'500000'],env=env(v),check=True)
PY
)
python3 "$here/archive_motion.py" results
python3 "$here/check_motion.py" results
echo "Results $work/results"
