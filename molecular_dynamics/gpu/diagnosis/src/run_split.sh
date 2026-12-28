#!/bin/sh
# From molecular_dynamics: sh gpu/diagnosis/src/run_split.sh [OpenMM-source.tar.gz]
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
cp "$here"/../results/v2/initial_*.npz .
v=wg128-narrow-dual-wide-center-motion-rank
python3 "$src/bench.py" pilot 1000 2 "$v" "$v-far8" "$v-far8wide" "$v-far8mask" "$v-far8-early" >pilot.txt
for stage in paired retry wide; do
    python3 "$here/bench_split.py" "$stage" >"$stage.txt"
done
python3 "$here/split_pair.py"
sh "$here/validate_split.sh"
caffeinate -i python3 "$here/long_split.py" >long.log 2>&1
python3 "$here/archive_split.py" results
python3 "$here/check_split.py" results
echo "Output $work/results"
