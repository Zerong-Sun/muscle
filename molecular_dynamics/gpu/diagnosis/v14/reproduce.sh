#!/bin/sh
# Optional pinned source tarball. Run in a new scratch tree, keeping all evidence.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR PYTHONOPTIMIZE V13_ORDER V13_TAG V13_BOUNDS
unset MD_REPORT MD_UPLOAD MD_PAIR TRACE_PAIR SAMPLE_VARIANT DUMP_VELOCITY AUDIT_ROUNDS
scratch=$(mktemp -d)
echo "V14 scratch directory $scratch"
cd "$scratch"
sh "$here/setup.sh" "$@"
python3 "$here/runmesh.py" screen >screen.log 2>&1
python3 "$here/bench14.py" pilot >pilot.log 2>&1
python3 "$here/bench14.py" trace V13 direct split both site sitepair both5_48_40_36 direct4_64_60_54 both6_36_36_32 >trace.log 2>&1
python3 "$here/runmesh.py" second >second.log 2>&1
python3 "$here/bench14.py" second >second-bench.log 2>&1
python3 "$here/bench14.py" trace flatfive rarefive tickfive tickrare flatfine tickfine rarefine flatfour lazy slower regular >trace2.log 2>&1
sh "$here/final.sh"
python3 "$here/retest.py" >repeat.log 2>&1
python3 "$here/more.py" >more.log 2>&1
python3 "$here/sustained.py" >sustained.log 2>&1
python3 "$here/pack.py" "$scratch/out"
python3 "$here/check.py" "$scratch/out"
