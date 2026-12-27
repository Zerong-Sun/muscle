#!/bin/sh
# Run in an empty scratch directory. All input coordinates come from OpenMM.
set -eu
python3 -c 'import openmm.app as a; from pathlib import Path; import shutil; shutil.copyfile(Path(a.__file__).parent/"data/test.pdb","villin.pdb")'
awk '/^ATOM +583 /{print "TER"}{print}' villin.pdb > split.pdb
gmx pdb2gmx -f split.pdb -o start.gro -p topol.top -ff amber99sb -water tip3p -ignh
cat > base <<'EOF'
cutoff-scheme = Verlet
nstlist = 10
coulombtype = PME
rcoulomb = 1
rvdw = 1
vdw-modifier = None
DispCorr = EnerPres
ewald-rtol = 1e-5
fourierspacing = 0.12
constraints = h-bonds
lincs-order = 6
lincs-iter = 2
pbc = xyz
EOF
grep -v "^constraints" base > em.mdp
cat >> em.mdp <<'EOF'
integrator = steep
emtol = 500
constraints = none
nsteps = 1800
EOF
gmx grompp -f em.mdp -c start.gro -p topol.top -o em.tpr
gmx mdrun -deffnm em -ntmpi 1 -ntomp 2 -pin off
cat base > warm.mdp
cat >> warm.mdp <<'EOF'
integrator = md
dt = 0.002
nsteps = 2500
gen-vel = yes
gen-temp = 300
gen-seed = 187
tcoupl = v-rescale
tc-grps = System
tau-t = 0.1
ref-t = 300
ld-seed = 111
EOF
gmx grompp -f warm.mdp -c em.gro -p topol.top -o warm.tpr
gmx mdrun -deffnm warm -ntmpi 1 -ntomp 2 -pin off
for fs in 1 2;do
 cat base > nve$fs.mdp
 cat >> nve$fs.mdp <<EOF
integrator = md
dt = 0.00$fs
nsteps = $((10000/fs))
comm-mode = Linear
nstcomm = 100
nstcalcenergy = $((100/fs))
nstenergy = $((100/fs))
nstlog = $((1000/fs))
verlet-buffer-tolerance = 0.001
EOF
 gmx grompp -f nve$fs.mdp -c warm.gro -p topol.top -o nve$fs.tpr
done
