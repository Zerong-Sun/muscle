#!/bin/sh
# From molecular_dynamics: sh gpu/diagnosis/src/run_tiers.sh [pinned-openmm.tar.gz]
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset PROFILE_HEADER OPENMM_PLUGIN_DIR SAMPLE_VARIANT DUMP_VELOCITY
v=wg128-narrow-dual-wide-center-motion-rank
test=$v-tierfusel
if [ "${1:-}" = --after-timing ]; then
    test -f control.csv && test -f confirm.csv && test -f deltas.csv
    sh "$src/probe.sh"
    sh "$src/list.sh"
else
    work=$(mktemp -d)
    echo "Scratch directory $work"
    cd "$work"
    sh "$src/prepare.sh" "$@"
    sh "$src/host.sh" > host.txt
    python3 "$src/system.py"
    python3 "$src/bench.py" pilot 1000 2 "$v" "$v-tier" "$v-tierall" "$v-tierlong" "$v-tiershort" >pilot.txt
    sh "$here/probe.sh" build
    DUMP_VELOCITY=1 SAMPLE_VARIANT=wg128-narrow-dual-wide-center python3 "$here/sample.py" windows
    clang++ -O3 -std=c++17 "$here/deltas.cpp" -o deltas
    ./deltas diagnosis >deltas.csv
    for mode in events flags; do
        python3 "$src/bench.py" "$mode" "$v" "$v-tier" "$v-tierlong"
    done
    python3 "$src/bench.py" fusion 1000 2 "$v" "$v-tierfuse" "$test" >fusion.txt
    python3 "$here/confirm_tiers.py" confirm >confirm.txt
    python3 "$here/confirm_tiers.py" control >control.txt
fi
python3 "$here/confirm_tiers.py" repeat >repeat.txt
python3 "$here/confirm_tiers.py" radius >radius.txt
sh "$here/validate_tiers.sh"
sh "$here/medium_tiers.sh"
python3 "$here/archive_tiers.py" results
python3 "$here/check_tiers.py" results
echo "Output $PWD/results"
