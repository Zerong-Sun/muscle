#!/bin/sh
# Full run from molecular_dynamics. Optional path to pinned OpenMM source tarball.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE ROUND_MASK AUDIT_ROUNDS TRACE_PAIR
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
python3 "$here/scout_joint.py"
python3 "$here/fit_joint.py"
# Freeze what is compared. A different numerical solver may round coefficients differently.
cmp joint.json "$src/joint.json"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
cp "$here"/../results/v2/initial_*.npz .
python3 "$here/screen_joint.py"
caffeinate -i sh "$here/time_joint.sh"
caffeinate -i sh "$here/finish_joint.sh"
python3 "$here/archive_joint.py" results
python3 "$here/check_joint.py" results
echo "Output $work/results"
