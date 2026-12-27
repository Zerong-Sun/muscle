#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
export OPENMM_CPU_THREADS=4
run_ns() {
    OPENMM_PLUGIN_DIR="$PWD/$1" /usr/bin/time -l python3 "$src/../../ordered/src/md.py" "ns_${1}_101" 101 500000 250 4 >"$1.log" 2>&1
}
run_ns simd &
p1=$!
run_ns scratch &
p2=$!
wait "$p1"
wait "$p2"
