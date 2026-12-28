#!/bin/sh
# Run inside the pinned OpenMM environment. Optional source tarball as in prepare.sh.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE ROUND_MASK AUDIT_ROUNDS TRACE_PAIR
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 "$src/system.py"
cp "$here"/../results/v2/initial_*.npz "$here"/../results/v9/initial_*.npz .
# Use the saved initial velocities for exact replay, even on a different run.
cp "$here"/../results/v10/initial_*.npz .
python3 "$here/long_energy.py" controls >controls.log 2>&1
mkdir trial
(
    cd trial
    sh "$src/prepare.sh" "$work/omm.tar.gz"
    cp ../initial_*.npz ../system.json ../constraints.csv .
    python3 "$here/free_energy.py"
    python3 "$here/replay_energy.py" >replay.log 2>&1
    python3 "$here/replay_energy.py" isolated >isolated.log 2>&1
    python3 "$here/validate_energy.py"
    python3 "$here/screen_energy.py" >screen.log 2>&1
    python3 "$here/screen_energy.py" half10 >half10.log 2>&1
    python3 "$here/ablate_energy.py" >ablate.log 2>&1
    python3 "$here/long_energy.py" test >long.log 2>&1
    sh "$src/host.sh" >timing_host.txt
    python3 "$here/bench_energy.py" >bench.log 2>&1
)
mkdir fast
(
    cd fast
    sh "$src/prepare.sh" "$work/omm.tar.gz"
    cp ../initial_*.npz ../system.json ../constraints.csv .
    python3 "$here/probe_schedule.py" >probe.log 2>&1
    sh "$src/host.sh" >fast_host.txt
    python3 "$here/confirm_energy.py" timing >timing.log 2>&1
    python3 "$here/validate_energy.py" fast
    python3 "$here/confirm_energy.py" long
)
python3 "$here/archive_energy.py" results
python3 "$here/check_energy.py" results
echo "Output $work/results"
