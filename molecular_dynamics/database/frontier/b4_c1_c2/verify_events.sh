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
for filename in ["EVENT_SHA256SUMS", "v14/SHA256SUMS", "v17/SHA256SUMS"]:
    manifest = Path(filename)
    rows = manifest.read_text().splitlines()
    for line in rows:
        digest, p = line.split("  ", 1)
        if hashlib.sha256((manifest.parent / p).read_bytes()).hexdigest() != digest:
            raise ValueError(p)
    print("Verified", filename, len(rows))
PY
for part in v14 v15 v16 v17 v18 v19 v20 v21; do
    echo "$part"
    "$PYTHON" -B -m pytest -p no:cacheprovider -o addopts='' -q "$part"/test_*.py
done
"$PYTHON" -B v18/evidence18.py --check
