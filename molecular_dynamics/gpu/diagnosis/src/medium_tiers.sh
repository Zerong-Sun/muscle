#!/bin/sh
# Radius comparison, same inputs and probes as the long outer list.
set -eu
here=$(cd "$(dirname "$0")";pwd -P)
src=$(cd "$here/../../src";pwd -P)
mode=wg128-narrow-dual-wide-center-motion-rank-tierfuse
for sample in events flags; do python3 "$src/bench.py" "$sample" "$mode"; done
python3 "$src/profile.py"
mkdir -p medium/diagnosis
(
    cd medium
    ln -s ../../diagnosis/libOpenMMOpenCL.dylib diagnosis/
    for f in ../*.top ../*.itp ../warm.gro; do ln -s "$f" .; done
    SAMPLE_VARIANT=$mode python3 "$here/sample.py" windows
)
diagnosis/tier_count medium/diagnosis/windows_*/*.bin >medium_coverage.csv
