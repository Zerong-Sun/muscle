#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V15_MODE
run_panel() {
    suffix=$1
    stage=$2
    shift 2
    python3 "$here/tasks.py" test "$@" >"test$suffix.log" 2>&1
    python3 "$here/tasks.py" trace "$@" >"trace$suffix.log" 2>&1
    python3 "$here/tasks.py" "$stage" >"$stage.log" 2>&1
}
run_panel '' pilot V14 cell cubic full lanes prep one
run_panel 2 second plain flat wide large prep25 flat25 preflat trans plain128
run_panel 3 third base128 cell128 cubic128 base256 cubic256 tile shared
