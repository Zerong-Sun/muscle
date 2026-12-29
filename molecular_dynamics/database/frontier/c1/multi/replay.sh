#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 ARROW_NUM_THREADS=1
PYTHON=${PYTHON:-../../../../../.venv/bin/python}
"$PYTHON" -B verify.py "$@"
"$PYTHON" -B -m pytest -q -p no:cacheprovider --confcutdir=. test_multidim.py
