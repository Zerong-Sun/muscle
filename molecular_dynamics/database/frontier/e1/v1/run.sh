#!/bin/sh
# Rerun the frozen E1 schedule in a new directory. Never append to the reference ledger.
set -eu
here=$(cd "$(dirname "$0")" && pwd -P)
if [ "$#" != 2 ]; then
    echo "Usage: sh run.sh NEW_DIRECTORY BUILT_PLUGINS" >&2
    exit 2
fi
unset PYTHONOPTIMIZE PYTHONPATH OPENMM_PLUGIN_DIR
export PYTHONDONTWRITEBYTECODE=1
build=$(cd "$2" && pwd -P)
mkdir "$1"
cd "$1"
clang -fobjc-arc -framework IOKit -framework Foundation "$here/thermal.m" -o thermal
./thermal
mkdir report
cp "$here/results/2026-12-29/E1/reference.npz" report/
python3 "$here/campaign.py" S01 S01 --thermal ./thermal
# S02 is a negative control. Only allow the exact documented checkpoint failure.
if python3 "$here/campaign.py" S02 S02 --thermal ./thermal --build "$build" >S02.log 2>&1; then
    echo 'S02 unexpectedly completed. Record the new behavior separately.' >&2
    exit 1
fi
grep -F "Writeback experiment does not support checkpoints" S02/003/log.txt
python3 "$here/fixed.py" S03 ./thermal
python3 "$here/pack.py" S03 report/S03
python3 "$here/explicit.py" S04 S04 ./thermal "$build"
python3 "$here/explicit.py" S05 S05 ./thermal "$build"
python3 "$here/extended.py" S06 ./thermal report/S03/raw.zip
python3 "$here/mirror.py" S07 ./thermal "$build"
for stage in S01 S02 S04 S05 S06 S07; do
    python3 "$here/pack.py" "$stage" "report/$stage"
done
python3 "$here/analyze.py" --create report
