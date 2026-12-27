#!/bin/sh
# Use the v1 Python environment on macOS arm64. All build outputs stay under a fresh scratch directory.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d)
echo "$scratch"
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
export OPENMM_CPU_THREADS=2
out="$scratch/results"
mkdir "$out" "$scratch/gmx" "$scratch/base" "$scratch/extra" "$scratch/cpu"
cd "$scratch/gmx"
sh "$src/../../src/replay.sh"
python3 "$src/gmx.py" "$out"
gmx mdrun -s nve2.tpr -nsteps 1500 -ntmpi 1 -ntomp 2 -pin off -deffnm sampled -noconfout >sampled.out 2>&1 &
pid=$!
sleep 0.25
sample "$pid" 30 1 -file gmx.sample
wait "$pid"
python3 "$src/gmx_sample.py" gmx.sample "$out/sample.csv"
cd "$scratch/base"
sh "$src/run.sh"
cp ommdata/*.csv "$out/"
python3 "$src/count_pairs.py" ommdata/blocks.csv
cd "$scratch/extra"
sh "$src/run.sh" extra
cp ommdata/times.csv "$out/extra.csv"
cp ommdata/accuracy.csv "$out/extra_check.csv"
cd "$scratch/cpu"
sh "$src/build_plugins.sh"
python3 "$src/compare.py"
python3 "$src/validate.py"
cp -R ab "$out/"
python3 "$src/summarize.py" "$out"
echo "$out"
