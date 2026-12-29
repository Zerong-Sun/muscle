#!/bin/sh
# Fixed V13 source archive and data only. Work in an empty directory.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE
sh "$here/../v13/setup.sh" "$@" >setup.log 2>&1
sh "$here/build.sh" >build.log 2>&1
python3 "$here/runmesh.py" ready >ready.log 2>&1
sh "$here/fast.sh" >fast.log 2>&1
