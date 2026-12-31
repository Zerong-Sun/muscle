#!/bin/sh
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$PYTHON" -B - <<'PY'
import hashlib
from pathlib import Path
if not __debug__:
    raise RuntimeError("Disable -O before verification")
for name in ['JOINT_SHA256SUMS','v22/SHA256SUMS','v25/SHA256SUMS']:
    manifest=Path(name)
    entries=manifest.read_text().splitlines()
    for line in entries:
        digest, rel=line.split('  ', 1)
        if hashlib.sha256((manifest.parent / rel).read_bytes()).hexdigest()!=digest:
            raise ValueError(rel)
    print('Verified',name,len(entries))
PY
for part in v22 v23 v24 v25 v26 v27 v28; do
    echo "$part"
    "$PYTHON" -B -m pytest -p no:cacheprovider -o addopts='' -q "$part"/test_*.py
done
"$PYTHON" -B v28/chart28.py --check
