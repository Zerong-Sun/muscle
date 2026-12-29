#!/bin/sh
# Bind only a single public A1 release. Never infer the newest split among multiple releases.
set -eu
tool=$(CDPATH="" cd "$(dirname "$0")" && pwd)
dest=${1:?provide a fresh output directory}
split=${2:-}
if [ -z "$split" ]; then
    split=$(/usr/bin/python3 -B - "$tool/../../../a1/v1" <<'PY'
from pathlib import Path
import sys
found = list(Path(sys.argv[1]).resolve().rglob("public/split.json"))
if len(found) != 1:
    raise SystemExit(f"Expected one A1 public split, found {len(found)}. Supply an explicit release.")
print(found[0])
PY
)
fi
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -B "$tool/transfer.py" run "$split" "$dest"
/usr/bin/python3 -B "$tool/transfer.py" replay "$split" "$dest"
