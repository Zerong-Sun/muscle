#!/bin/sh
# Build under an isolated scratch directory. Run from the project's pinned macOS venv.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$src/../../.." && pwd)
work=$(mktemp -d)
echo "$work"
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
export OPENMM_CPU_THREADS=2
unset NB_INNER NB_OUTER NB_ALL_BINS OPENMM_PLUGIN_DIR
cd "$work"
cp "$root"/data/v1/* .
shasum -a 256 -c SHA256SUMS
mkdir archive micro
sh "$root/short_range/src/build_plugins.sh"
sh "$src/build.sh"
sh "$src/build_shells.sh"
sh "$src/audit_build.sh"
(cd micro && sh "$src/probe.sh")
python3 "$src/bench.py"
python3 "$src/ablate.py"
for skin in 0.04 0.07 0.10; do
    OPENMM_PLUGIN_DIR="$work/trace" NB_INNER=$skin python3 "$src/md.py" "trace_${skin#0.}" 0 300 50 2 2>"trace$skin.log"
done
OPENMM_PLUGIN_DIR="$work/trace_shells" python3 "$src/md.py" trace_bins 0 300 50 2 2>bins.log
python3 "$src/audit.py"
for mode in indexed shells; do
    for seed in 101 202 303; do
        OPENMM_PLUGIN_DIR="$work/$mode" python3 "$src/md.py" "long_${mode}_$seed" "$seed" 25000 50 2
    done
done
python3 "$src/collect.py" results
python3 "$src/report.py" results
echo "$work/results"
python3 "$src/plot.py" results
