#!/bin/sh
# Replay each version in a separate interpreter. No GPU or data downloads.
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$(cd ../../../.. && pwd)${PYTHONPATH:+:$PYTHONPATH}"
"$PYTHON" -B -c 'import sys, numpy; sys.exit(0 if __debug__ else "enable Python assertions")'
for version in v1 v2 v3 v4 v5; do
    echo "Replaying $version"
    (cd "$version" && "$PYTHON" -B -m pytest -p no:cacheprovider -o addopts='' -q test_*.py)
done
"$PYTHON" -B v2/score.py --check
"$PYTHON" -B v5/audit.py --check
"$PYTHON" -B prefix_variance.py --check
"$PYTHON" -B costs.py --check
"$PYTHON" -B - <<'PY'
import hashlib
from pathlib import Path
for f in [Path("v3/SHA256SUMS"),Path("SHA256SUMS")]:
    for row in f.read_text().splitlines():
        checksum, name = row.split("  ",1)
        p = f.parent/name
        if hashlib.sha256(p.read_bytes()).hexdigest()!=checksum:
            raise ValueError(p)
    print("Verified", f, len(f.read_text().splitlines()), "files")
PY
