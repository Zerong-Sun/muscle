#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
v=wg128-narrow-dual-wide-center-motion-rank
python3 "$here/../../src/bench.py" pilot 1000 2 "$v" "$v-joint7" "$v-even7" "$v-joint8" "$v-grad12" >pilot.txt
python3 "$here/bench_joint.py" >timing.txt
