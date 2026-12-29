#!/bin/sh
# Invoke with "sh replay.sh" anywhere. Everything transient stays below c1.
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 ARROW_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PYTHON=${PYTHON:-../../../../.venv/bin/python}
scratch=$(mktemp -d "$PWD/.check.XXXXXXXX")
trap 'rm -rf "$scratch"' EXIT
export TMPDIR="$scratch"
"$PYTHON" -B verify.py "$@"
"$PYTHON" -B -m pytest -q -p no:cacheprovider --confcutdir=. --basetemp="$scratch/tests" test_c1.py
