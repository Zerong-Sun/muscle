#!/bin/sh
# Matched 10 ps diagnostics. One setting changed relative to the 2 fs baseline.
set -eu
for key in fine list buffer; do
 case "$key" in
  buffer) sed "s/verlet-buffer-tolerance = 0.001/verlet-buffer-tolerance = -1/" nve2.mdp > buffer.mdp; echo "rlist = 1.15" >> buffer.mdp ;;
  fine) sed 's/fourierspacing = 0.12/fourierspacing = 0.08/' nve2.mdp > fine.mdp ;;
  list) sed 's/nstlist = 10/nstlist = 1/' nve2.mdp > list.mdp ;;
 esac
 gmx grompp -f "$key.mdp" -c warm.gro -p topol.top -o "$key.tpr" > "$key.prep" 2>&1
 /usr/bin/time -l gmx mdrun -s "$key.tpr" -deffnm "$key" -ntmpi 1 -ntomp 2 -pin off -noconfout > "$key.out" 2>&1
 echo Total-Energy | gmx energy -f "$key.edr" -o "$key.xvg" -xvg none > "$key.energy" 2>&1
done
