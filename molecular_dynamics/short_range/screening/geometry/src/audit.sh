#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
export OPENMM_CPU_THREADS=1
for v in scalar simd wide stream scratch plain reuse block; do
    case "$v" in
      scalar|reuse)
        case "$v" in scalar) cp exact.cpp src/CpuNeighborList.cpp ;; reuse) cp reuse.cpp src/CpuNeighborList.cpp ;; esac
        sh "$orig/link.sh" partial src/CpuNeighborList.cpp
      ;;
    esac
    python3 "$src/kernel.py" "$v"
    python3 "$src/audit_build.py" "$v"
    sh "$orig/link.sh" "audit_$v" src/CpuNonbondedForceVec4.cpp
    OPENMM_PLUGIN_DIR="$PWD/audit_$v" python3 "$src/audit.py" "$v"
    cut -d, -f1-8 "archive/order_$v.csv" | cmp - archive/order_ordered.csv
    echo "$v sequence OK"
done
