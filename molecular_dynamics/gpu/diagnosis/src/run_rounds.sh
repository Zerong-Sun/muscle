#!/bin/sh
# Run from molecular_dynamics with the pinned OpenMM wheel and optional upstream archive.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE ROUND_MASK AUDIT_ROUNDS TRACE_PAIR
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
cp "$here"/../results/v2/initial_*.npz .
v=wg128-narrow-dual-wide-center-motion-rank
python3 "$src/bench.py" pilot 1000 2 "$v" "$v-far8wide" "$v-roundmark" "$v-roundfar" "$v-roundgroup" >pilot.txt
for stage in balanced holdout; do
    python3 "$here/bench_rounds.py" "$stage" >"$stage.txt"
done
sh "$here/validate_rounds.sh" >validate.log 2>&1 || { tail -25 validate.log; exit 1; }
caffeinate -i python3 "$here/long_rounds.py" >long.log 2>&1
python3 "$here/archive_rounds.py" results
python3 "$here/check_rounds.py" results
echo "Output $work/results"
