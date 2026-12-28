#!/bin/sh
# From scratch root, after the fresh V2/V8 trajectories and plugin validation.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
test "$(grep -c '^Completed' controls.log)" -eq 6
cp initial_303.npz initial_404.npz initial_505.npz trial/
cd trial
python3 "$here/bench_fp.py" >timing.txt
python3 "$here/long_fp.py" test >long.log 2>&1 || { tail -12 long.log|cut -c1-140; exit 1; }
