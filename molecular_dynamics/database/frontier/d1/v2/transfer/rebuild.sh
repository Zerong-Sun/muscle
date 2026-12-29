#!/bin/sh
# From the repository root, pass a new output directory and an external cache.
set -eu
out=$1
cache=$2
mkdir "$out"
m=molecular_dynamics.database.frontier.d1.v2.transfer
p=${PYTHON:-.venv/bin/python}
h=${H5PYTHON:-/Users/zero/anaconda3/bin/python}
gpu=${MDPYTHON:-outputs/dynamic/c5/env/bin/python}
unset OPENMM_PLUGIN_DIR
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
"$p" -B -m "$m.acquire" "$cache"
"$p" -B -m "$m.fit" "$out/fit"
for domain in 1ng6A02 1rquA01 2a28A00 1pyvA00; do
    "$h" -B -m "$m.extract" "$out/data" "$cache" "$domain"
    "$gpu" -B -m "$m.reference" "$out" "$domain" prep 320_1 348_1 348_2 320_2
done
for job in input sequence start; do
    "$p" -B -m "$m.predict" "$out" "$job"
done
"$h" -B -m "$m.long" "$out" "$cache" "$out/long"
"$p" -B -m "$m.score" "$out"
"$p" -B -m "$m.audit" "$out" "$out/audit"
"$p" -B -m "$m.figure" "$out/audit/crossed.csv" "$out/transfer.svg"
"$p" -B -m "$m.velocity" "$out" sample
"$p" -B -m "$m.velocity" "$out" score
