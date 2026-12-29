#!/bin/sh
# From the repository root. Leave all frozen outputs untouched.
set -eu
V=molecular_dynamics/database/frontier/d1/v1
M=molecular_dynamics.database.frontier.d1.v1
ID=2026-12-29-D1-001
PYTHON=${PYTHON:-.venv/bin/python}
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" -B -m "$M.experiment" verify "$V/runs/$ID"
"$PYTHON" -B -m "$M.endpoints.probe" verify "$V/endpoints/2026-12-29-D1-B01"
"$PYTHON" -B -m "$M.lag.response" verify "$V/lag/runs/2026-12-29-D1-L01"
"$PYTHON" -B "$V/synthetic/experiment.py" verify "$V/synthetic/runs/2026-12-29-D1-S01"
"$PYTHON" -B -m "$M.rebuild.replay" --verify --run "$V/runs/$ID" --out "$V/rebuild/$ID"
"$PYTHON" -B -m "$M.rebuild.summary" "$V/rebuild/$ID"
"$PYTHON" -B -m pytest -q tests/test_d1.py tests/test_d1_lag.py tests/test_d1_synthetic.py
