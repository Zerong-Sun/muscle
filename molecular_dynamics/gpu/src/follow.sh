#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")";pwd -P)
fast=wg128-narrow-dual-wide
balanced=$fast-center
python3 "$src/bench.py" follow 5000 8 stock "$fast" "$balanced" >follow.txt
tail -4 follow.txt
python3 "$src/bench.py" events "$balanced"
python3 "$src/bench.py" flags "$balanced"
python3 "$src/profile.py"
python3 "$src/report.py"
python3 "$src/geometry.py"
