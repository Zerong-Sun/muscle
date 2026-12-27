#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
export OPENMM_CPU_THREADS=4
v=$1
steps=${2:-500000}
tag=ns_${v}_101
if test "$steps" != "500000"; then tag=ns_${v}_${steps}_101; fi
OPENMM_PLUGIN_DIR="$PWD/$v" /usr/bin/time -l python3 "$src/../../ordered/src/md.py" "$tag" 101 "$steps" 250 4 > "$tag.log" 2>&1
