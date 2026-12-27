#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
export OPENMM_CPU_THREADS=4
for v in simd wide scratch reuse block; do
    case "$v" in
      simd) cp exact.cpp src/CpuNeighborList.cpp ;;
      reuse) cp reuse.cpp src/CpuNeighborList.cpp ;;
    esac
    python3 "$src/kernel.py" "$v"
    python3 "$src/trace.py"
    sh "$orig/link.sh" "trace_$v" src/CpuNeighborList.cpp src/CpuNonbondedForceVec4.cpp src/CpuNonbondedForce.cpp
    OPENMM_PLUGIN_DIR="$PWD/trace_$v" python3 "$orig/md.py" "verify_trace_$v" 101 1000 250 4 2>"$v.trace"
    cmp "archive/verify_trace_$v.csv" archive/verify_ordered.csv
    echo 'call,outer_groups,outer_bytes,active_groups,tested_groups,scanned_groups,view_bytes,rebuilt_groups,valid_lanes' >"archive/trace_$v.csv"
    awk -F, '/^G,/ {sub(/^G/,i+0);print;i++}' "$v.trace" >>"archive/trace_$v.csv"
done
