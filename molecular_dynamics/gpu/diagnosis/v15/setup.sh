#!/bin/sh
# In a clean scratch directory. Optional argument is the pinned OpenMM tarball.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V15_MODE
sh "$here/../v14/setup.sh" "$@"
python3 "$here/../v14/longrun.py" gate V13 tickfive rarefine >gate.log
cp "$here/../results/v11/initial_909.npz" "$here/../results/v11/initial_1010.npz" .
sh "$here/build.sh" shared >shared.log 2>&1
sh "$here/build.sh" tuned >tune.log 2>&1
sh "$here/build.sh" group >group.log 2>&1
