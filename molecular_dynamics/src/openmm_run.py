"""Run on the common GRO and GROMACS topology in the current directory."""
import time
start=time.perf_counter()
import os, sys, json
import psutil
proc=psutil.Process()
marks=[]
def mark(phase):
    marks.append(dict(phase=phase,elapsed_s=time.perf_counter()-start,
                      rss_bytes=proc.memory_info().rss,threads=proc.num_threads()))
mark('python')
import openmm as mm
import openmm.app as app
from openmm import unit as u
import numpy as np
mark('imports')
fs=int(sys.argv[1])
mode=sys.argv[2] if len(sys.argv)>2 else 'run'
prefix=mode+str(fs)
gro=app.GromacsGroFile('warm.gro')
top=app.GromacsTopFile('topol.top', periodicBoxVectors=gro.getPeriodicBoxVectors(),
                       includeDir=os.environ['GMX_INC'])
vel=np.array([[float(l[i:i+8]) for i in (44,52,60)] for l in open('warm.gro').readlines()[2:-1]])
mark('input')
system=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,
                        constraints=app.HBonds,rigidWater=True,removeCMMotion=True,
                        ewaldErrorTolerance=1e-5)
assert system.getNumParticles()==len(vel)==8867
groups={}
for j,f in enumerate(system.getForces()):
    name=type(f).__name__
    if name=="CMMotionRemover":
        f.setFrequency(100)
        continue
    if mode=='groups':
        groups[name]=j
        f.setForceGroup(j)
        if name=='NonbondedForce':
            groups['reciprocal']=30
            f.setReciprocalSpaceForceGroup(30)
    if name=='NonbondedForce':
        nb=f
        nb.setPMEParameters(3.12341327434,42,40,36)
mark('system')
integ=mm.VerletIntegrator(fs*0.001)
integ.setConstraintTolerance(1e-6)
ctx=mm.Context(system,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'2'})
mark('context')
ctx.setPositions(gro.positions)
ctx.setVelocities(vel*u.nanometer/u.picosecond)
ctx.applyConstraints(1e-6)
ctx.applyVelocityConstraints(1e-6)
def energy():
    s=ctx.getState(energy=True)
    return (s.getKineticEnergy()+s.getPotentialEnergy()).value_in_unit(u.kilojoule_per_mole)
e0=energy()
mark('initial_energy')
grid=list(nb.getPMEParametersInContext(ctx))
print(prefix,grid,marks[-1],flush=True)
if mode=='groups':
    import random
    timings={name:[] for name in groups}
    timings['all']=[]
    for r in range(15):
        integ.step(10)
        names=list(timings)
        random.Random(r).shuffle(names)
        for name in names:
            flag=-1 if name=='all' else 1<<groups[name]
            ctx.getState(forces=True,groups=flag)
            t=time.perf_counter()
            for i in range(12):
                ctx.getState(forces=True,groups=flag)
            timings[name].append((time.perf_counter()-t)/12)
    json.dump(timings,open('groups.json','w'),indent=2)
else:
    t=time.perf_counter()
    data=[[0,e0]]
    for i in range(1,11 if mode=='profile' else 101):
        integ.step(100//fs)
        data.append([i/10,energy()])
        if i in (1,10,50,100):mark('block'+str(i))
    duration=time.perf_counter()-t
    np.savetxt(prefix+'.xvg',data,fmt='%.9f')
    print('duration',duration,'final',data[-1],flush=True)
    json.dump(dict(version=mm.__version__,seconds=duration,grid=grid,marks=marks),
              open(prefix+'.json','w'),indent=2)
