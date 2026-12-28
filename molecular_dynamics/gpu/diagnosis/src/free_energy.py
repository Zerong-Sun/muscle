"""Control with no forces or constraints. Examine just the velocity round trip."""
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np

from long_energy import SEEDS, V9, env

VARIANTS = ['control','quotient','impulse']


def measure(mode):
    from run import context, mm
    ctx, _, _ = context()
    masses = np.array([ctx.getSystem().getParticleMass(i)._value for i in range(8867)])
    del ctx
    particles = mm.System()
    for m in masses:
        particles.addParticle(m)
    with open('free_'+mode+'.csv','x') as out:
        w = csv.writer(out)
        w.writerow('device seed dt_ps step changed max_abs_nm_ps delta_kinetic_kJ_mol velocity_hash'.split())
        for dt in (.002,.001,1/512):
            integrator = mm.VerletIntegrator(dt)
            p = mm.Platform.getPlatformByName('OpenCL')
            ctx = mm.Context(particles,integrator,p,{'Precision':'single','DeviceIndex':'0','UseCpuPme':'false'})
            device = p.getPropertyValue(ctx,'DeviceName')
            assert device == 'Apple M2 Pro' and p.getPropertyValue(ctx,'Precision') == 'single'
            for seed in SEEDS[:3]:
                with np.load(f'initial_{seed}.npz') as data:
                    ctx.setPositions(data['x'])
                    ctx.setVelocities(data['v'])
                    v = data['v']
                previous = 0
                for i in [0,1,10,1000]:
                    if i:
                        integrator.step(i-previous)
                    v1 = ctx.getState(velocities=True).getVelocities(asNumpy=True)._value
                    if not i:
                        assert np.array_equal(v,v1)
                    change = .5*np.sum(masses[:,None]*(v1-v)*(v1+v))
                    w.writerow([device,seed,dt,i,np.count_nonzero(v1-v),abs(v1-v).max(),change,
                                hashlib.sha256(v1.tobytes()).hexdigest()])
                    previous = i
            del ctx


if __name__=='__main__':
    if len(sys.argv)>1:
        measure(sys.argv[1])
    else:
        for arm in VARIANTS:
            v = V9 if arm=='control' else V9+'-'+arm
            subprocess.run([sys.executable,__file__,arm],env=env(v),check=True)
