#!/bin/sh
# Fixed M2 Pro environment. Optional upstream OpenMM source tarball.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE ROUND_MASK AUDIT_ROUNDS TRACE_PAIR
unset MD_BOND MD_CARRY MD_CM MD_CENTRAL MD_REG MD_JOIN
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 - "$src/system.py" <<'PY'
import runpy,sys
s = runpy.run_path(sys.argv[1])['s']
with open('mass.csv','x') as out:
    print('atom,mass_Da',file=out)
    for i in range(s.getNumParticles()):
        print(i,s.getParticleMass(i)._value,sep=',',file=out)
PY
cp "$here"/../results/v2/initial_*.npz "$here"/../results/v9/initial_*.npz "$here"/../results/v10/initial_*.npz .
cp "$here"/../results/v11/initial_*.npz .
python3 "$here/long_origin.py" controls >controls.log 2>&1
for dir in trial refine; do
    mkdir "$dir"
    (cd "$dir" && sh "$src/prepare.sh" "$work/omm.tar.gz" && cp ../initial_*.npz ../constraints.csv ../system.json .)
done
(
    cd trial
    python3 "$here/walk_origin.py" >walk.log 2>&1
    python3 "$here/trace_origin.py" screen >screen.log 2>&1
)
(
    cd refine
    python3 "$here/refine_origin.py" >refine.log 2>&1
    python3 "$here/validate_origin.py"
    python3 "$here/factor_origin.py" >factor.log 2>&1
    python3 "$here/confirm_origin.py"
    sh "$src/host.sh" >timing_host.txt
    python3 "$here/bench_origin.py" >bench.log 2>&1
)
python3 "$here/archive_origin.py" results
python3 "$here/check_origin.py" results
echo "Output $work/results"
