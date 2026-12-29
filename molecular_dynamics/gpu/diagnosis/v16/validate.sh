#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V16_LAYOUT V16_DUMP
python3 "$here/tasks.py" long V14 >control.log 2>&1
python3 "$here/tasks.py" long large >long.log 2>&1
python3 "$here/panels16.py" repeat confirm sustained >final.log 2>&1
