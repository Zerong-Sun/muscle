#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
for threads in 1 4; do
    for seed in 202 303; do
        for label in fixed ordered; do
            export OPENMM_CPU_THREADS="$threads" OPENMM_PLUGIN_DIR="$PWD/$label"
            python3 "$src/md.py" "verify_${label}_${seed}_$threads" "$seed" 500 1 "$threads"
        done
        cmp "archive/verify_fixed_${seed}_$threads.csv" "archive/verify_ordered_${seed}_$threads.csv"
    done
done
