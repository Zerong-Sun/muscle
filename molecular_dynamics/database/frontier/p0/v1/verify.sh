#!/bin/sh
# Run from this directory. All output goes to a fresh directory.
set -eu
export PYTHONDONTWRITEBYTECODE=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${CPU:?Python 3.11 with NumPy 2.4.6}"
: "${B3:?Python 3.9 with NumPy 1.26.2}"
d=$1
mkdir "$d"
for task in boundaries returns review; do
    /usr/bin/time -p "$CPU" -B "$task.py" "$d"
done
/usr/bin/time -p "$B3" -B corroborate.py "$d"
PYTHONPATH="${TMTOOLS:-}" /usr/bin/time -p "$CPU" -B grouping.py "$d"
/usr/bin/time -p "$CPU" -B ledger.py "$d"
count=0
for dir in a1/v2 a2/v2 a4/v2 b1/v3 b2/v3 b3/v5; do
    for f in "../../$dir/results/2026-12-31/01-p0/"*.csv; do
        cmp "$f" "$d/$(basename "$f")"
        count=$((count+1))
    done
done
test "$count" -eq 26
echo "26 archived tables matched"
