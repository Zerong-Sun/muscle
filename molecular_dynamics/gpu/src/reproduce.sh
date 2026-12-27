#!/bin/sh
# Independent rerun, requiring macOS, Apple M2 Pro and the pinned environment.
set -eu
src=$(cd "$(dirname "$0")";pwd -P)
export PYTHONDONTWRITEBYTECODE=1 GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" OPENMM_CPU_THREADS=4
unset OPENMM_PLUGIN_DIR PROFILE_HEADER
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
fast=wg128-narrow-dual-wide
python3 "$src/bench.py" long stock:101
python3 "$src/bench.py" screen 1000 4 stock rebuild ratio dual early box narrow residual wg128 pack unroll thin wide center mid
python3 "$src/bench.py" combine 1500 4 stock rebuild wg64 wg32 wg128 wg128-dual wg128-narrow wg128-narrow-dual wg64-narrow-dual "$fast"
python3 "$src/bench.py" confirm 3000 8 stock rebuild wg128-narrow wg128-narrow-dual "$fast"
for mode in events flags; do
    python3 "$src/bench.py" "$mode" rebuild ratio dual early thin wg128 wg128-narrow wg128-narrow-dual "$fast"
done
python3 "$src/audit.py" rebuild ratio dual early thin box narrow wg128 wg128-narrow wg128-narrow-dual "$fast"
python3 "$src/verify_tiles.py"
python3 "$src/short_drift.py"
python3 "$src/bench.py" long "$fast:101" stock:202 "$fast:202" "$fast-center:101" "$fast-center:202"
sh "$src/follow.sh"
python3 "$src/matched.py"
python3 "$src/summary.py"
python3 "$src/archive.py" results
(cd results && python3 "$src/plot.py")
python3 "$src/check.py" results
echo "Output directory $work/results"
