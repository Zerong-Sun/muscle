#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V16_LAYOUT V16_DUMP
sh "$here/../v14/setup.sh" "$@"
python3 "$here/../v14/longrun.py" gate V13 tickfive rarefine >gate.log
cp "$here"/../results/v11/initial_*.npz "$here/../results/v12/initial_1212.npz" .
sh "$here/build.sh" >deposit.log 2>&1
sh "$here/flex.sh" >flex.log 2>&1
