#!/bin/sh
# Run from repository root. CPU-only offline replay never retrieves the A1 review key.
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
v=molecular_dynamics/database/frontier/d1/v2
m=molecular_dynamics.database.frontier.d1.v2
p=${PYTHON:-.venv/bin/python}
shasum -a 256 -c "$v/../v1/SHA256SUMS" >/dev/null
shasum -a 256 -c "$v/SHA256SUMS" >/dev/null
old=molecular_dynamics.database.frontier.d1.v1
v1="$v/../v1"
id=2026-12-29-D1-001
if test -d "$v/../../b3/v1/panel/sealed"; then
  sh "$v1/verify.sh"
  "$p" -B -m "$m.endpoints.score" --verify
else
  echo 'Public checkout. Verify B3 receipts and re-generate predictions without sealed endpoints.'
  "$p" -B -m "$old.experiment" verify "$v1/runs/$id"
  "$p" -B -m "$old.lag.response" verify "$v1/lag/runs/2026-12-29-D1-L01"
  "$p" -B "$v1/synthetic/experiment.py" verify "$v1/synthetic/runs/2026-12-29-D1-S01"
  "$p" -B -m "$old.rebuild.replay" --verify --run "$v1/runs/$id" --out "$v1/rebuild/$id"
  "$p" -B -m "$old.rebuild.summary" "$v1/rebuild/$id"
fi
"$p" -B -m "$m.verify"
"$p" -B -m "$m.transfer.repeat"
"$p" -B -m "$m.physical.review" verify
"$p" -B -m "$m.blind.submit" verify "$v/blind/runs/2026-12-29-D1-B02"
"$p" -B "$v/reviewer/review.py" verify
"$p" -B -m "$m.dynamics.experiment" verify "$v/dynamics/runs/2026-12-29-D1-T02"
"$p" -B -m "$m.experimental.replay" verify "$v/experimental/runs/2026-12-29-D1-X01"
"$p" -B -m "$m.temperature.experiment" verify "$v/temperature/runs/2026-12-29-D1-H02"
"$p" -B -m "$m.joint.score" --verify
"$p" -B -m pytest -q tests/test_d1*.py
