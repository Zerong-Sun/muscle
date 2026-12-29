#!/bin/sh
# Run AFTER K02 accuracy in a scratch directory and with an idle accelerator.
set -eu
W=$(cd "$(dirname "$0")" && pwd)
V="$W/../v1"
P=$1
T=$2
thermal=$3
build=$4
sweep=$5
neighbor=$6
cd "$T"
mkdir -p exclusive
run_case() {
    stage=$1
    shift
    date
    echo "start $stage"
    "$P" -B "$W/exclusive.py" "$T/exclusive/$stage.jsonl" "$P" -B "$@" >"$T/$stage-formal.log" 2>&1
    echo "complete $stage"
}
run_case X01 "$V/extended.py" "$T/X01" "$thermal" "$V/results/2026-12-29/E1/S03/raw.zip"
run_case F01 "$W/batch.py" F01 "$T/F01" "$thermal" "$build" "$T/F01"
run_case N02 "$W/neighbor/run.py" "$neighbor" "$T/N02"
run_case Y02 "$W/sync/run.py" "$T/Y02" --build "$build" --thermal "$thermal"
run_case K02 "$W/sweep/run.py" timed "$T/K02" --build "$sweep" --thermal "$thermal"
for stage in X02 X03 X04 R01; do
    run_case "$stage" "$W/batch.py" "$stage" "$T/$stage" "$thermal" "$build" "$T/F01"
done
run_case K03 "$W/sustained.py" "$T/K03" "$T/K02" "$sweep" "$thermal"
run_case X05 "$W/x05.py" "$T/X05" "$thermal" "$build" "$T/F01"
run_case K04 "$W/marathon.py" "$T/K04" "$T/K02" "$sweep" "$thermal"
