#!/bin/sh
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PYTHON" -B - <<'PY'
import hashlib
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O")
for filename in ["CROSS_SHA256SUMS", "v7/SHA256SUMS", "v9/SHA256SUMS", "v12/SHA256SUMS"]:
    manifest = Path(filename)
    rows=manifest.read_text().splitlines()
    for line in rows:
        digest, p = line.split("  ", 1)
        if hashlib.sha256((manifest.parent / p).read_bytes()).hexdigest() != digest:
            raise ValueError(p)
    print("Verified", filename, len(rows))
PY
"$PYTHON" -B -m pytest -p no:cacheprovider -o addopts='' -q v[6-9]/test_*.py v1[0-3]/test_*.py
"$PYTHON" -B cross_state.py --check
