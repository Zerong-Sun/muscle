#!/bin/sh
# Build and verify in an empty scratch directory. Accept an optional OpenMM source archive.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR PYTHONOPTIMIZE V13_ORDER V13_TAG V13_BOUNDS
unset MD_REPORT MD_UPLOAD MD_PAIR TRACE_PAIR SAMPLE_VARIANT DUMP_VELOCITY AUDIT_ROUNDS
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
cp "$here"/../results/v2/initial_101.npz "$here"/../results/v2/initial_202.npz "$here"/../results/v9/initial_303.npz "$here"/../results/v9/initial_404.npz "$here"/../results/v9/initial_505.npz .
sh "$here/build.sh"
sh "$here/diagnostics.sh"
python3 "$here/preflight.py" >preflight.log
