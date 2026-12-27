"""Same positions, direct force only. Generate one shared frame series in the ordered plugin."""
import os,sys,subprocess,csv,hashlib
from pathlib import Path
import numpy as np
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
if len(sys.argv)==1:
    from fit import variants
    for v in ['combo','ref',*variants,'compare']:
        subprocess.run([sys.executable,__file__,v],check=True,env=dict(os.environ,OPENMM_CPU_THREADS='1',OPENMM_PLUGIN_DIR=str(Path('combo' if v=='compare' else v).resolve())))
    sys.exit()
import openmm as mm
from openmm import app,unit as u
v=sys.argv[1]
assert str(Path('combo' if v=='compare' else v).resolve()/'libOpenMMCPU.dylib') in mm.pluginLoadedLibNames
g=app.GromacsGroFile('warm.gro')
top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.environ['GMX_INC'])
s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True)
nb=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
nb.setPMEParameters(3.12341327434,42,40,36)
nb.setForceGroup(3)
nb.setReciprocalSpaceForceGroup(4)
def context():
    integrator=mm.VerletIntegrator(.002)
    integrator.setConstraintTolerance(1e-6)
    return mm.Context(s,integrator,mm.Platform.getPlatformByName('CPU'),{'Threads':'1','DeterministicForces':'true'}),integrator
if v=='combo':
    ctx,integ=context()
    ctx.setPositions(g.positions)
    ctx.setVelocities(np.array([[float(r[k:k+8]) for k in (44,52,60)] for r in Path('warm.gro').read_text().splitlines()[2:-1]]))
    ctx.applyConstraints(1e-6);ctx.applyVelocityConstraints(1e-6)
    frames=[]
    for k in range(96):
        frames.append(ctx.getState(positions=True).getPositions(asNumpy=True)._value)
        integ.step(1)
    for k in range(4):frames.append(frames[k*20]+np.array([1.75,2.15,1.95])*(k+1))
    np.save('frames.npy',frames)
    del ctx,integ
else: ref=np.load('baseline.npz')
if v not in ('combo','ref'): exact=np.load('exact.npz')
ctx,integ=context()
forces=[];energy=[]
with open('archive/audit_'+('combo' if v=='compare' else v)+'.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('frame relative_l2 max_component energy_delta force_sha256 energy_sha256 ref_l2 ref_max_component ref_energy_delta'.split())
    for k,frame in enumerate(np.load('frames.npy')):
        ctx.setPositions(frame)
        state=ctx.getState(forces=True,energy=True,groups={3})
        force=state.getForces(asNumpy=True)._value
        e=state.getPotentialEnergy()._value
        if v=='combo':
            forces.append(force);energy.append(e)
            a,b=force,e
        else:a,b=ref['forces'][k],ref['energy'][k]
        if v=='ref':
            forces.append(force);energy.append(e)
            ar,br=force,e
        elif v!='combo':ar,br=exact['forces'][k],exact['energy'][k]
        else:ar,br=a,b
        def compare(f0,e0):
            delta=force-f0
            return [np.linalg.norm(delta)/np.linalg.norm(f0),np.max(np.abs(delta)),e-e0]
        w.writerow([k,*compare(a,b),digest(force),digest(np.array([e])),*compare(ar,br)])
if v=='combo':np.savez('baseline.npz',forces=forces,energy=energy)
if v=='ref':np.savez('exact.npz',forces=forces,energy=energy)
