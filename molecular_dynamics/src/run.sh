#!/bin/sh
# macOS time utility. Prepare nve1.tpr and nve2.tpr in the working directory first.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
export OPENMM_CPU_THREADS=2
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
for f in 2 1; do
 /usr/bin/time -l gmx mdrun -s nve$f.tpr -deffnm gmx$f -ntmpi 1 -ntomp 2 -pin off -noconfout > gmx$f.out 2>&1
 echo Total-Energy | gmx energy -f gmx$f.edr -o gmx$f.xvg -xvg none > gmx$f.energy 2>&1
 /usr/bin/time -l python3 "$here/openmm_run.py" $f > run$f.out 2>&1
done
python3 "$here/openmm_run.py" 2 groups
sh "$here/variants.sh"
