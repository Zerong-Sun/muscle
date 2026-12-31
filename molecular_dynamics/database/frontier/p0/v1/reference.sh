#!/bin/sh
# From repository root. Use a fresh destination and the original frozen preparations.
set -eu
f=molecular_dynamics/database/frontier
old="$f/d1/v2/transfer/runs/2026-12-29-D1-E02"
out=$1
case "${2:-initial}" in
    initial) domains="1ng6A02 1pyvA00 1rquA01 2a28A00"; seed=31903 ;;
    followup) domains="1ng6A02 2a28A00"; seed=31904 ;;
    *) exit 2 ;;
esac
mkdir "$out"
for domain in $domains; do
    mkdir "$out/$domain"
    cp "$old/$domain/prep.npz" "$out/$domain/"
    "$GPU" -B -c '
import sys
from pathlib import Path
from molecular_dynamics.database.frontier.d1.v2.transfer.reference import run
seed=int(sys.argv[4])
for t in (("320_3","348_3") if seed==31903 else ("320_4",)):
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],t,seed)
    print(sys.argv[3],t,flush=True)
' "$old/data" "$out" "$domain" "$seed"
    cmp "$old/$domain/prep.npz" "$out/$domain/prep.npz"
    rm "$out/$domain/prep.npz"
done
