#!/bin/sh
# Run inside an empty scratch directory. The optional first argument is the upstream tarball.
set -eu
src=$(cd "$(dirname "$0")";pwd -P)
root=$(cd "$src/../..";pwd -P)
test ! -e omm && test ! -e plugin && test ! -e topol.top || exit 2
rev=b399af4725573963b46d6c1083fdcf7a37615857
test "$(python3 -c 'import openmm;print(openmm.version.git_revision)')" = "$rev"
if [ $# -eq 1 ]; then cp "$1" omm.tar.gz
else curl -fsSL --retry 2 "https://codeload.github.com/openmm/openmm/tar.gz/$rev" -o omm.tar.gz; fi
echo 'ed6496c2a9a351529e573fbb568483266588066695249eb01a2cf74ecc79ea7a  omm.tar.gz' | shasum -a 256 -c -
mkdir omm
tar -xf omm.tar.gz -C omm --strip-components=1 '*/platforms/opencl' '*/platforms/common' '*/libraries/*/include'
cp "$root"/data/v1/* .
shasum -a 256 -c SHA256SUMS
unset PROFILE_HEADER OPENMM_PLUGIN_DIR
sh "$src/build.sh"
sh "$src/probe.sh"
sh "$src/list.sh"
