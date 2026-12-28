#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
PYTHONPATH="$here" python3 -c 'from bench_joint import confirm; confirm()' >confirm.txt
PYTHONPATH="$here" python3 -c 'from bench_joint import select; from split_report import read; from interleave_split import run; run(select(read("balanced.csv"))[0],64)'
sh "$here/validate_joint.sh" >validate.log 2>&1 || { tail -16 validate.log|cut -c1-200; exit 1; }
python3 "$here/long_joint.py" >long.log 2>&1 || { tail -10 long.log|cut -c1-200; exit 1; }
