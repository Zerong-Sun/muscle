#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "$1" in /*) ;; *) echo "Supply a fresh absolute output directory." >&2; exit 2;; esac
test ! -e "$1"
mkdir -p "$1"
dest="$1"
export OPENMM_CPU_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python_cmd=${PYTHON:-python3}
receipt() { shasum -a 256 "$1/freeze.json" | cut -d ' ' -f1; }
sh run.sh "$dest/production" 5
"$python_cmd" -B evidence.py "$dest/production" "$dest/predictions" "$(receipt "$dest/production")"
pred=$(receipt "$dest/predictions")
"$python_cmd" -B extend.py "$dest/production" "$dest/predictions" "$dest/extended" "$pred"
sh returns.sh "$dest/returns"
"$python_cmd" -B score.py "$dest" "$dest/scores" "$pred" "$(receipt "$dest/extended")" "$(receipt "$dest/returns")"
