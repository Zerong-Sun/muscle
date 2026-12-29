#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
set -- V13 tickfive rarefine
python3 "$here/longrun.py" gate "$@" >gate.log 2>&1
python3 "$here/physics.py" all "$@" >physics.log 2>&1
python3 "$here/bench14.py" confirm "$@" >confirm.log 2>&1
python3 "$here/bench14.py" extend "$@" >extend.log 2>&1
python3 "$here/longrun.py" run "$@" >long.log 2>&1
