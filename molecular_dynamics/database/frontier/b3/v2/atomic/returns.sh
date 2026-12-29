#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "$1" in /*) ;; *) exit 2;; esac
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
cp search_atomic.py return_runs.py RETURN.md reference/public/start.pdb "$stage/"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENMM_CPU_THREADS=1
(cd "$stage" && "${PYTHON:-python3}" -B return_runs.py start.pdb "$1")
