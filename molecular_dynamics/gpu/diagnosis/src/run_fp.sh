#!/bin/sh
# From molecular_dynamics on the pinned Apple GPU. Optional OpenMM source tarball.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE ROUND_MASK AUDIT_ROUNDS TRACE_PAIR
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
cp "$here"/../results/v2/initial_*.npz .
mkdir baseline trial
cp gen/dual.cl gen/even7.cl baseline/
clang++ -std=c++17 -O2 "$here/rounding.cpp" -framework OpenCL -o rounding
python3 "$here/fp_search.py" >search.log
cmp fp7.json "$src/fp7.json"
(cd trial && sh "$src/prepare.sh" "$work/omm.tar.gz")
cp initial_101.npz initial_202.npz system.json constraints.csv trial/
python3 "$here/fp_verify.py"
(cd trial && python3 "$here/validate_fp.py")
caffeinate -i python3 "$here/long_fp.py" controls >controls.log 2>&1
caffeinate -i sh "$here/finish_fp.sh"
python3 "$here/archive_fp.py" results
python3 "$here/check_fp.py" results
echo "Output $work/results"
