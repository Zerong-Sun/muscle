#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V16_LAYOUT V16_DUMP
sh "$here/audit.sh" >audit.log 2>&1
python3 "$here/readgrid.py" linear largeSort small medium large largeHalo largeSkip long sparse256 sign >grid.log 2>&1
python3 "$here/panels16.py" physics >accuracy.log 2>&1
