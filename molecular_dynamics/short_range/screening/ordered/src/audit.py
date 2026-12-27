"""Audit the ordered stream for identical frames with one thread. No trajectory timing."""
import os,sys,ctypes as ct,hashlib,csv
from pathlib import Path
import numpy as np
import openmm as mm
from openmm import app,unit as u
name=sys.argv[1]
plugin=Path(os.environ['OPENMM_PLUGIN_DIR'])/'libOpenMMCPU.dylib'
assert str(plugin) in mm.pluginLoadedLibNames and name in ('fixed','ordered')
lib=ct.CDLL(str(plugin))
lib.auditReset.restype=ct.POINTER(ct.c_uint64)
lib.auditRead.restype=ct.POINTER(ct.c_uint16)
g=app.GromacsGroFile('warm.gro')
top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.environ['GMX_INC'])
s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True)
assert s.getNumParticles()==8867
nb=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
nb.setPMEParameters(3.12341327434,42,40,36)
nb.setForceGroup(3)
nb.setReciprocalSpaceForceGroup(4)
def context():
    integ=mm.VerletIntegrator(.002)
    integ.setConstraintTolerance(1e-6)
    return mm.Context(s,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'1','DeterministicForces':'true'}),integ
if name=='fixed':
    ctx,integ=context()
    ctx.setPositions(g.positions)
    ctx.setVelocities(np.array([[float(r[k:k+8]) for k in (44,52,60)] for r in Path('warm.gro').read_text().splitlines()[2:-1]]))
    ctx.applyConstraints(1e-6)
    ctx.applyVelocityConstraints(1e-6)
    buf=[]
    for k in range(96):
        lib.auditReset()
        buf.append(ctx.getState(positions=True).getPositions(asNumpy=True)._value)
        integ.step(1)
    for k in range(4):
        buf.append(buf[k*20]+np.array([1.75,2.15,1.95])*(k+1))
    np.save('frames.npy',np.asarray(buf))
    del ctx,integ
ctx,integ=context()
def digest(x):return hashlib.sha256(x.tobytes()).hexdigest()
with open('archive/order_'+name+'.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('frame candidates capacity_bytes active pairs order_sha256 force_sha256 energy_sha256'.split())
    for k,x in enumerate(np.load('frames.npy')):
        ctx.setPositions(x)
        count=lib.auditReset()
        state=ctx.getState(forces=True,energy=True,groups={3})
        visited,capacity,active=count[:3]
        assert 0<active<=visited
        events=np.ctypeslib.as_array(lib.auditRead(),shape=(active,7))
        mask=events[:,6]
        assert mask.min()>0 and mask.max()<16
        w.writerow([k,visited,capacity,active,np.bitwise_count(mask).sum(),digest(events),
                    digest(state.getForces(asNumpy=True)._value),digest(np.array([state.getPotentialEnergy()._value]))])
