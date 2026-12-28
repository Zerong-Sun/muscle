"""Rigid motion with the original constraints and masses, no external forces or COM removal."""
import csv
from pathlib import Path
import sys
import subprocess
import numpy as np
from trace_origin import variant,env,PILOT


def run(arm):
    from run import context,mm
    ctx,_,_=context()
    s=mm.XmlSerializer.clone(ctx.getSystem())
    del ctx
    for i in reversed(range(s.getNumForces())):
        s.removeForce(i)
    m=np.array([s.getParticleMass(i)._value for i in range(8867)])
    assert s.getNumConstraints()==8576 and s.getNumForces()==0
    a,b,d=np.loadtxt('constraints.csv',delimiter=',',skiprows=1,unpack=True)
    a,b=a.astype(int),b.astype(int)
    with open('rotor_'+arm+'.csv','x') as out:
        w=csv.writer(out)
        w.writerow('seed step protein_K water_K protein_max_nm water_max_nm'.split())
        for seed in PILOT:
            integ=mm.VerletIntegrator(.002)
            integ.setConstraintTolerance(1e-6)
            p=mm.Platform.getPlatformByName('OpenCL')
            c=mm.Context(s,integ,p,{'Precision':'single','DeviceIndex':'0','UseCpuPme':'false'})
            assert p.getPropertyValue(c,'DeviceName')=='Apple M2 Pro'
            with np.load(f'initial_{seed}.npz') as start:
                c.setPositions(start['x'])
                c.setVelocities(start['v'])
            for i in range(0,20001,100):
                if i:
                    integ.step(100)
                state=c.getState(positions=True,velocities=True)
                x,v=[f(asNumpy=True)._value for f in (state.getPositions,state.getVelocities)]
                k=.5*m*(v*v).sum(axis=1)
                err=np.abs(np.linalg.norm(x[a]-x[b],axis=1)-d)
                w.writerow([seed,i,k[:584].sum(),k[584:].sum(),max(err[a<584]),max(err[a>=584])])
            del c,integ
            print(arm,seed,flush=True)


if __name__=='__main__':
    if sys.argv[1]=='one':
        run(sys.argv[2])
    else:
        for arm in sys.argv[1:]:
            subprocess.run([sys.executable,__file__,'one',arm],env=env(variant(arm)),check=True)
