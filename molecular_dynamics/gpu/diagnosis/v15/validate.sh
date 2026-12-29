#!/bin/sh
# After screen.sh. These full trajectories are never used to estimate speed.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V15_MODE
python3 "$here/tasks.py" long V14 >control.log 2>&1
python3 "$here/panels15.py" physics >accuracy.log 2>&1
python3 "$here/tasks.py" long cubic256 >long.log 2>&1
python3 "$here/panels15.py" repeat confirm sustained >final.log 2>&1
