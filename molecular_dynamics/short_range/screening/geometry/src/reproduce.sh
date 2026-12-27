#!/bin/sh
# From molecular_dynamics, using the pinned Apple Silicon virtual environment.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
root=$(cd "$src/../../../.." && pwd)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
export OPENMM_CPU_THREADS=4
unset NB_INNER NB_OUTER NB_ALL_BINS OPENMM_PLUGIN_DIR
work=$(mktemp -d)
echo "$work"
cd "$work"
mkdir archive
cp "$root"/data/v1/* .
shasum -a 256 -c SHA256SUMS
sh "$root/short_range/src/build_plugins.sh"
sh "$orig/build.sh"
mkdir replay
cp -R include obj src compile.sh hilbert jama fixed.cpp fixed.h ordered.cpp ordered.h replay/
cp "$root"/data/v1/* replay/
(cd replay && mkdir archive && sh "$orig/audit.sh" && sh "$src/trace_base.sh")
cp replay/frames.npy .
cp replay/archive/order_ordered.csv replay/archive/trace_ordered.csv replay/archive/verify_trace_ordered.csv archive/
sh "$src/build.sh"
python3 "$src/mask_test.py"
sh "$src/audit.sh"
sh "$src/trace.sh"
python3 "$src/bench.py"
sh "$src/long.sh"
python3 "$src/confirm.py"
python3 "$src/collect.py" results
python3 "$src/check.py" results
echo "$work/results"
