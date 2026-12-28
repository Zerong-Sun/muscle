"""Villin OpenCL driver. Start from a scratch copy of data/v1."""
import os, sys, time, hashlib, json
from pathlib import Path
import numpy as np
import openmm as mm
from openmm import unit as u, app

def context(split=False,reference=False,remove_cm=True):
    g=app.GromacsGroFile('warm.gro')
    top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.environ['GMX_INC'])
    s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True,removeCMMotion=remove_cm,ewaldErrorTolerance=1e-5)
    assert s.getNumParticles()==8867
    for f in s.getForces():
        if isinstance(f,mm.NonbondedForce):
            f.setPMEParameters(3.12341327434,42,40,36)
            if split:
                f.setForceGroup(1)
                f.setReciprocalSpaceForceGroup(2)
        if isinstance(f,mm.CMMotionRemover): f.setFrequency(100)
    integ=mm.VerletIntegrator(.002)
    integ.setConstraintTolerance(1e-6)
    if reference:
        return mm.Context(s,integ,mm.Platform.getPlatformByName('Reference')),integ,{}
    p=mm.Platform.getPlatformByName('OpenCL')
    if os.getenv('OPENMM_PLUGIN_DIR'):
        assert (Path(os.environ['OPENMM_PLUGIN_DIR'])/'libOpenMMOpenCL.dylib').resolve() in [Path(x).resolve() for x in mm.pluginLoadedLibNames]
    else:
        assert any('/OpenMM.libs/lib/plugins/libOpenMMOpenCL.dylib' in x for x in mm.pluginLoadedLibNames)
    ctx=mm.Context(s,integ,p,{'Precision':'single','DeviceIndex':'0','UseCpuPme':'false'})
    props={k:p.getPropertyValue(ctx,k) for k in p.getPropertyNames()}
    assert props['DeviceName']=='Apple M2 Pro' and props['Precision']=='single' and props['UseCpuPme']=='false'
    ctx.setPositions(g.positions)
    ctx.applyConstraints(1e-6)
    return ctx,integ,props

def main():
    tag,seed,steps,interval=sys.argv[1:]
    seed,steps,interval=map(int,(seed,steps,interval))
    assert steps%interval==0
    start=time.perf_counter()
    ctx,integ,props=context()
    ctx.setVelocitiesToTemperature(300*u.kelvin,seed)
    ctx.applyVelocityConstraints(1e-6)
    base=Path(tag)
    long=base.name.startswith('ns_')
    digest=lambda v:hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()
    def log(k):
        state=ctx.getState(energy=True,positions=long,velocities=long,forces=long)
        e=state.getPotentialEnergy()._value
        kin=state.getKineticEnergy()._value
        assert np.isfinite(e+kin)
        extra=''
        if long:
            x,v,f=[getter(asNumpy=True)._value for getter in (state.getPositions,state.getVelocities,state.getForces)]
            assert all(np.isfinite(a).all() for a in (x,v,f))
            extra=','+','.join(map(digest,[x,v,f]))+f',{np.max(np.linalg.norm(f,axis=1)):.8g}'
            if k%25000==0: np.save(str(base)+f'_{k}.npy',x)
        out.write(f'{k},{.002*k:.5f},{e:.10f},{kin:.10f},{e+kin:.10f}{extra}\n')
        out.flush()
    with base.with_suffix('.csv').open('w') as out:
        out.write('step,ps,potential,kinetic,total'+(',x,v,f,max_force' if long else '')+'\n')
        log(0)
        t=time.perf_counter()
        for k in range(interval,steps+1,interval):
            integ.step(interval)
            log(k)
        loop=time.perf_counter()-t
    meta=dict(seed=seed,steps=steps,interval=interval,loop_s=loop,init_s=t-start,openmm=mm.version.git_revision,version=mm.__version__,props=props,variant=os.getenv('VARIANT','stock'))
    base.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(meta, flush=True)
if __name__=='__main__':main()
