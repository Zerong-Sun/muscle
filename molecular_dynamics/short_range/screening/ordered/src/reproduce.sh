#!/bin/sh
# One self-contained run, no modification of system plugins or archived data.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
base=$(cd "$src/../.." && pwd)
root=$(cd "$base/../.." && pwd)
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
export OPENMM_CPU_THREADS=4
unset NB_INNER NB_OUTER NB_ALL_BINS OPENMM_PLUGIN_DIR
work=$(mktemp -d)
echo "$work"
cd "$work"
mkdir archive previous
cp "$root"/data/v1/* .
shasum -a 256 -c SHA256SUMS
sh "$root/short_range/src/build_plugins.sh"
cp -R include src obj compile.sh jama hilbert previous/
(cd previous && sh "$base/src/build.sh" && sh "$base/src/build_shells.sh")
cp -R previous/shells .
sh "$src/build.sh"
sh "$src/audit.sh"
python3 "$src/bench.py"
sh "$src/verify_short.sh"
for label in fixed ordered; do
    OPENMM_PLUGIN_DIR="$work/$label" /usr/bin/time -l python3 "$src/md.py" ns_${label}_101 101 500000 250 4 >"$label.log" 2>&1
done
python3 "$src/collect.py" results
python3 "$src/check.py" results
echo "$work/results"
