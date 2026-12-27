#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
orig="$src/../../ordered/src"
root=$(cd "$src/../../../.." && pwd)
export OPENMM_CPU_THREADS=4 GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
unset OPENMM_PLUGIN_DIR CHECK_ONLY
work=$(mktemp -d)
echo "Working in $work"
cd "$work"
mkdir archive
cp "$root"/data/v1/* .
shasum -a 256 -c SHA256SUMS
sh "$root/short_range/src/build_plugins.sh"
sh "$orig/build.sh"
OPENMM_PLUGIN_DIR="$PWD/ordered" python3 "$orig/md.py" verify_ordered 101 1000 250 4
sh "$src/build.sh" combo sum load lj unroll nr1 nr1only inline spec mask
sh "$src/stage.sh"
sh "$src/asm.sh"
python3 "$src/isa.py"
python3 "$src/audit.py"
sh "$src/long.sh" combo
sh "$src/long.sh" nr1 25000
sh "$src/long.sh" nr1
python3 "$src/separation.py"
./stages
python3 "$src/bench.py"
./direct
sh "$src/inverse.sh"
python3 "$src/collect.py" results
python3 "$src/check.py" results
