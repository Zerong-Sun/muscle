#!/bin/sh
set -eu
cd "$(dirname "$0")"
dest=${1:?fresh absolute destination}
case "$dest" in /*) ;; *) exit 2;; esac
test ! -e "$dest"
mkdir -p "$dest"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
for p in experimental trajectory; do
  ids=""
  for m in base selective adaptive; do
    /usr/bin/python3 -B stage.py "$p" "$m" "$dest/$p-$m" > "$dest/$p-$m.log" 2>&1 &
    ids="$ids $!"
  done
  for pid in $ids; do wait "$pid"; done
done
/usr/bin/python3 -B judge_runs.py "$dest"
