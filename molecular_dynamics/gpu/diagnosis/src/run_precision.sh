#!/bin/sh
# Rebuild all variants in one new scratch directory. Optional upstream source tarball.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY PYTHONOPTIMIZE ROUND_MASK AUDIT_ROUNDS TRACE_PAIR
unset MD_BOND MD_CARRY MD_CM MD_CENTRAL MD_REG MD_JOIN MD_LOCAL MD_DIRECT MD_MESH MD_REPORT MD_UPLOAD MD_SYNC MD_POLISH MD_TIGHT MD_POLISH_TIGHT
work=$(mktemp -d)
echo "Scratch directory $work"
cd "$work"
sh "$src/prepare.sh" "$@"
sh "$src/host.sh" >host.txt
python3 - "$src/system.py" <<'PY'
import runpy,sys
s=runpy.run_path(sys.argv[1])['s']
with open('mass.csv','x') as out:
    print('atom,mass_Da',file=out)
    for i in range(s.getNumParticles()):
        print(i,s.getParticleMass(i)._value,sep=',',file=out)
PY
for version in v2 v9 v10 v11 v12; do
    cp "$here"/../results/"$version"/initial_*.npz .
done
for dir in test forces sync refine; do
    mkdir "$dir"
    (cd "$dir" && ln -s ../plugin ../gen ../list ../probe . && cp ../initial_*.npz ../mass.csv ../constraints.csv ../system.json . && cp "$src"/../../data/v1/* .)
done
python3 "$here/long_precision.py" controls >control.log 2>&1
python3 "$here/rotor_precision.py" bond100 >rotor.log 2>&1
export PYTHONPATH="$here${PYTHONPATH:+:$PYTHONPATH}"
(
    cd test
    python3 -c 'from trace_origin import batch,PILOT;batch("screen",["tight"],PILOT,300)' >tight.log 2>&1
)
(
    cd forces
    python3 -c 'from trace_origin import batch;batch("smoke",["bond100","local","realspace","mesh","allforce","tight"],[101],1)' >smoke.log 2>&1
    python3 -c 'from trace_origin import batch,PILOT;batch("screen",["allforce"],PILOT,300);batch("screen",["local","mesh","realspace"],PILOT,200)' >sweep.log 2>&1
    python3 "$here/work_precision.py" bond100 tight allforce >work.log 2>&1
)
(
    cd sync
    python3 "$here/rotor_precision.py" sync tight >rotor.log 2>&1
    python3 -c 'from trace_origin import batch,PILOT;batch("screen",["sync"],PILOT,300)' >sync.log 2>&1
    python3 "$here/water_precision.py" bond100 sync >water.log 2>&1
)
(
    cd refine
    python3 "$here/rotor_precision.py" close refit >rotor.log 2>&1
    python3 "$here/water_precision.py" close >water.log 2>&1
    python3 "$here/water_precision.py" allforce >fullwater.log 2>&1
    python3 "$here/work_precision.py" close >closework.log 2>&1
    python3 "$here/replay_precision.py" >replay.log 2>&1
    python3 "$here/validate_precision.py"
    python3 "$here/confirm_precision.py" compare
    python3 "$here/confirm_precision.py" confirm
    sh "$src/host.sh" >timing_host.txt
    python3 "$here/bench_precision.py" >bench.log 2>&1
)
python3 "$here/archive_precision.py" results
python3 "$here/check_precision.py" results
echo "Output $work/results"
