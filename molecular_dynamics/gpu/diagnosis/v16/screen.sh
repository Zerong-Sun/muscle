#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V16_LAYOUT V16_DUMP
for phase in test trace pilot; do
    python3 "$here/tasks.py" "$phase" >"$phase.log" 2>&1
done
set -- sparse sparse256 sparseSort sign dense brick brickSign long longSign slab slabSign cube cubeSign rod rodSign even evenSign
python3 "$here/tasks.py" test "$@" >test2.log 2>&1
python3 "$here/tasks.py" trace "$@" >trace2.log 2>&1
python3 "$here/tasks.py" second >second.log 2>&1
