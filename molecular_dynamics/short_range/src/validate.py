"""Compare direct forces and energies of both private CPU builds, single-thread, at the same snapshots."""
from pathlib import Path
import csv,os,sys,subprocess
import numpy as np
if len(sys.argv)==1:
    for variant in ('control','indexed'):
        subprocess.run([sys.executable,__file__,variant],check=True,env=dict(os.environ,
          OPENMM_CPU_THREADS='1',OPENMM_PLUGIN_DIR=str(Path(variant).resolve())))
    a,b=(np.load(v+'.npz') for v in ('control','indexed'))
    with open('ab/check.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('step relative_l2 force_max_abs energy_abs'.split())
        for i,(p,q) in enumerate(zip(a['forces'],b['forces'])):
            diff=np.linalg.norm(p-q)/np.linalg.norm(p)
            w.writerow([20*i,diff,np.max(abs(p-q)),abs(a['energies'][i]-b['energies'][i])])
            assert diff<1e-5
    sys.exit()
import openmm as mm
from openmm import app,unit as u
label=sys.argv[1]
assert Path(label+'/libOpenMMCPU.dylib').resolve() in [Path(x) for x in mm.pluginLoadedLibNames]
g=app.GromacsGroFile('warm.gro')
top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.getenv('GMX_INC','/opt/homebrew/share/gromacs/top'))
s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True)
nb=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
nb.setPMEParameters(3.12341327434,42,40,36)
nb.setForceGroup(3);nb.setReciprocalSpaceForceGroup(4)
integ=mm.VerletIntegrator(0.002)
integ.setConstraintTolerance(1e-6)
ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'1'})
ctx.setPositions(g.positions)
ctx.setVelocities(np.array([[float(r[k:k+8]) for k in (44,52,60)] for r in Path('warm.gro').read_text().splitlines()[2:-1]]))
ctx.applyConstraints(1e-6);ctx.applyVelocityConstraints(1e-6)
if label=='control':
    frames=[]
    for i in range(8):
        frames.append(ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer))
        integ.step(20)
    np.save('frames.npy',frames)
forces=[]; energies=[]
for frame in np.load('frames.npy'):
    ctx.setPositions(frame)
    state=ctx.getState(forces=True,energy=True,groups={3})
    forces.append(state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer))
    energies.append(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
np.savez(label+'.npz',forces=forces,energies=energies)
