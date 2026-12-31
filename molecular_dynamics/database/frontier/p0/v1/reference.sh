#!/bin/sh
# From repository root. Use a fresh destination and the original frozen preparations.
set -eu
f=molecular_dynamics/database/frontier
old="$f/d1/v2/transfer/runs/2026-12-29-D1-E02"
out=$1
mkdir "$out"
for domain in 1ng6A02 1pyvA00 1rquA01 2a28A00; do
    mkdir "$out/$domain"
    cp "$old/$domain/prep.npz" "$out/$domain/"
    "$GPU" -B -c '
import sys
from pathlib import Path
from molecular_dynamics.database.frontier.d1.v2.transfer.reference import run
for t in ("320_3","348_3"):
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],t,31903)
    print(sys.argv[3],t,flush=True)
' "$old/data" "$out" "$domain"
    cmp "$old/$domain/prep.npz" "$out/$domain/prep.npz"
    rm "$out/$domain/prep.npz"
done
