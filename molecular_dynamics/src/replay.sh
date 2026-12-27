#!/bin/sh
# Run in a fresh external scratch directory.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cp "$here"/../data/v1/* .
shasum -a 256 -c SHA256SUMS
for fs in 1 2;do
  gmx grompp -f nve$fs.mdp -c warm.gro -p topol.top -o nve$fs.tpr
done
