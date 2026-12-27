"""Fixed-volume protein measurement. Each invocation loads just one local CPU plugin."""
import time
start=time.perf_counter()
import json, os, sys, hashlib
from pathlib import Path
import numpy as np
import openmm as mm
from openmm import unit as u, app
tag=sys.argv[1]
seed,steps,interval,threads=map(int,sys.argv[2:6])
assert interval>0 and steps%interval==0
folder=Path(os.environ['OPENMM_PLUGIN_DIR'])
assert (folder/'libOpenMMCPU.dylib').resolve() in [Path(name).resolve() for name in mm.pluginLoadedLibNames]
g=app.GromacsGroFile('warm.gro')
top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.environ['GMX_INC'])
s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True,removeCMMotion=True,ewaldErrorTolerance=1e-5)
for f in s.getForces():
    if isinstance(f,mm.NonbondedForce): f.setPMEParameters(3.12341327434,42,40,36)
    if isinstance(f,mm.CMMotionRemover): f.setFrequency(100)
integ=mm.VerletIntegrator(.002)
integ.setConstraintTolerance(1e-6)
ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':str(threads),'DeterministicForces':'true'})
ctx.setPositions(g.positions)
ctx.applyConstraints(1e-6)
if seed==0:
    ctx.setVelocities(np.array([[float(r[k:k+8]) for k in (44,52,60)] for r in Path('warm.gro').read_text().splitlines()[2:-1]]))
else:
    ctx.setVelocitiesToTemperature(300*u.kelvin,seed)
ctx.applyVelocityConstraints(1e-6)
path=Path('archive')/tag
check=tag.startswith(('ns_','verify_'))
def log(k):
    state=ctx.getState(energy=True,positions=check,velocities=check,forces=check)
    e=state.getPotentialEnergy()._value
    kin=state.getKineticEnergy()._value
    assert np.isfinite(e+kin)
    extra=''
    sep=',' if check else ''
    if check:
        series=[getter(asNumpy=True)._value for getter in (state.getPositions,state.getVelocities,state.getForces)]
        extra=','.join(hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for v in series+[np.array([e,kin])])
    out.write(f'{k},{.002*k:.5f},{e:.10f},{kin:.10f},{e+kin:.10f}{sep}{extra}\n')
    out.flush()
with path.with_suffix('.csv').open('w') as out:
    out.write('step,ps,potential,kinetic,total'+(',x_sha256,v_sha256,f_sha256,ek_sha256' if check else '')+'\n')
    log(0)
    t=time.perf_counter()
    for k in range(interval,steps+1,interval):
        integ.step(interval)
        log(k)
    loop=time.perf_counter()-t
metadata=dict(deterministic=True,variant=folder.name,seed=seed,threads=threads,steps=steps,interval=interval,loop_s=loop,init_s=t-start,openmm=mm.version.git_revision)
path.with_suffix('.json').write_text(json.dumps(metadata,indent=2)+'\n')
print(tag,loop,flush=True)
