#!/bin/sh
# Check published samples in place. No network, private test inputs or new MD runs.
set -eu
here=$(CDPATH='' cd "$(dirname "$0")" && pwd)
PYTHON=$("${PYTHON:-$here/../../../.venv/bin/python}" -c 'import sys;print(sys.executable)')
export PYTHON OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 ARROW_NUM_THREADS=1
cd "$here"
(
    cd b4
    "$PYTHON" -B audit.py
    "$PYTHON" -B -m pytest -o addopts='' -q -p no:cacheprovider test_b4.py a1/test_routes.py
)
sh c1/replay.sh --strict
sh c1/multi/replay.sh --strict
(
    cd c2
    "$PYTHON" -B verify.py
    "$PYTHON" -B -m pytest -o addopts='' -q -p no:cacheprovider test_c2.py
)
