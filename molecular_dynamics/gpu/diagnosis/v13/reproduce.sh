#!/bin/sh
# Optional argument is the pinned OpenMM source archive used by prepare.sh.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR PYTHONOPTIMIZE V13_ORDER V13_TAG V13_BOUNDS
unset MD_REPORT MD_UPLOAD MD_PAIR TRACE_PAIR SAMPLE_VARIANT DUMP_VELOCITY AUDIT_ROUNDS
scratch=$(mktemp -d)
echo "V13 scratch directory $scratch"
cd "$scratch"
sh "$here/setup.sh" "$@"
python3 "$here/trials.py" screen 2000 4 32501 V12 A-normal B-normal full B-mid B-long B-extra reuse-mid reuse-long
python3 "$here/trials.py" layout 2000 4 35001 V12 V12_bin V12_hilbert V12_split B-mid_split B-normal_split reuse-mid_split
python3 "$here/validate.py" list V12_split B-normal A-normal B-normal_split V12_hilbert V12
sh "$here/post.sh"
python3 "$here/truth.py" reference
python3 "$here/truth.py" stock V12 V12_hilbert V12_split A-normal B-normal full B-normal_split
python3 "$here/pair.py"
python3 "$here/validate.py" long >long.log &
pid=$!
python3 "$here/validate.py" dual >dual.log
wait "$pid"
python3 "$here/confirm.py" >confirm.log
python3 "$here/batch.py" >batch.log
python3 "$here/archive.py" "$scratch/out"
python3 "$here/check.py" "$scratch/out"
