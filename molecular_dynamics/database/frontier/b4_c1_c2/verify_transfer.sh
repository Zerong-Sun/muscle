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
for name in ['TRANSFER_SHA256SUMS','v29/SHA256SUMS','v32/SHA256SUMS','v34/SHA256SUMS','v35/SHA256SUMS','v37/SHA256SUMS']:
    manifest=Path(name)
    entries=manifest.read_text().splitlines()
    for line in entries:
        digest, rel=line.split('  ', 1)
        if hashlib.sha256((manifest.parent / rel).read_bytes()).hexdigest()!=digest:
            raise ValueError(rel)
    print('Verified',name,len(entries))
PY
for part in v29 v30 v31 v32 v33 v34 v35 v35/checks v36 v37 v38 v39 v40 v41; do
    echo "$part"
    "$PYTHON" -B -m pytest -p no:cacheprovider -o addopts='' -q "$part"/test_*.py
done
