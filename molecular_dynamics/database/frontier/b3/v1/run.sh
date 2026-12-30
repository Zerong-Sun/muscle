#!/bin/sh
# Run in a fresh staging directory containing only the anonymous A files and code.
set -eu
cd "$(dirname "$0")"
dest=${1:?provide a new absolute output path}
case "$dest" in /*) ;; *) exit 2;; esac
test ! -e "$dest"
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
cp model.py policy.py search.py propagate.cpp PROTOCOL.md "$stage"
mkdir "$stage/public"
panel=${2:-panel}
case "$panel" in panel|replication|midrange) ;; *) exit 2;; esac
cp "$panel"/public/*.npy "$stage/public/"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
(cd "$stage" && "${PYTHON:-/usr/bin/python3}" -B search.py public "$dest")
