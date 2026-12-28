"""Step-resolved writeback and global translation diagnostics on the actual GPU."""
import csv
import hashlib
import subprocess
import sys

import numpy as np

from trace_origin import PILOT, ARMS, variant, env

N = 512
MODES = ('control',*ARMS)


def read_state(ctx):
    st = ctx.getState(positions=True,velocities=True)
    return st.getPositions(asNumpy=True)._value,st.getVelocities(asNumpy=True)._value


def state_hash(x,v):
    return hashlib.sha256(x.tobytes()+v.tobytes()).hexdigest()


def rms(a):
    return np.sqrt(np.mean(np.sum(a*a,axis=1)))


def walk(mode):
    from run import context
    with open(f'walk_{mode}.csv','x') as out:
        w = csv.writer(out)
        w.writerow('seed step step_rms_nm sum_rms_nm sum_max_nm Kcm_kJ_mol com_nm xv_sha256'.split())
        for seed in PILOT:
            ctx,integrator,_ = context()
            masses = np.array([ctx.getSystem().getParticleMass(i)._value for i in range(8867)])
            weights = masses/masses.sum()
            with np.load(f'initial_{seed}.npz') as data:
                ctx.setPositions(data['x'])
                ctx.setVelocities(data['v'])
            prev,v = read_state(ctx)
            x0 = prev
            summed = np.zeros_like(prev)
            for i in range(1,N+1):
                integrator.step(1)
                x,v = read_state(ctx)
                # OpenMM returns the leapfrog half-step velocity. Residual
                # also includes velocity reconstruction and periodic reimaging.
                r = (x-prev)-float(np.float32(.002))*v
                summed += r
                cm = weights@v
                w.writerow([seed,i,rms(r),rms(summed),abs(summed).max(),.5*masses.sum()*(cm@cm),
                            np.linalg.norm(weights@(x-x0)),state_hash(x,v)])
                prev = x
            del ctx,integrator


def free(mode):
    """Inertial reference uses the rounded displacement itself as the exact increment."""
    from run import mm
    particles = mm.System()
    for i in range(8867):
        particles.addParticle(1.)
    integrator = mm.VerletIntegrator(.002)
    platform = mm.Platform.getPlatformByName('OpenCL')
    ctx = mm.Context(particles,integrator,platform,{'Precision':'single','DeviceIndex':'0','UseCpuPme':'false'})
    assert platform.getPropertyValue(ctx,'DeviceName')=='Apple M2 Pro'
    with open(f'free_{mode}.csv','x') as out:
        w = csv.writer(out)
        w.writerow('seed shift_nm step rms_nm max_nm velocity_changes'.split())
        for seed in PILOT:
            with np.load(f'initial_{seed}.npz') as data:
                for shift in (0.,-2.,16.):
                    ctx.setPositions(data['x']+shift)
                    ctx.setVelocities(data['v'])
                    x0,v0 = read_state(ctx)
                    dx = (np.float32(v0)*np.float32(.002)).astype(float)
                    prev = 0
                    for i in (1,100,1000,10000):
                        integrator.step(i-prev)
                        x,v = read_state(ctx)
                        err = x-x0-i*dx
                        w.writerow([seed,shift,i,rms(err),abs(err).max(),np.count_nonzero(v!=v0)])
                        prev = i


if __name__=='__main__':
    if len(sys.argv)>1:
        mode = sys.argv[1]
        if mode in ('control','carry'):
            free(mode)
        walk(mode)
    else:
        for mode in MODES:
            print(mode,flush=True)
            subprocess.run([sys.executable,__file__,mode],env=env(variant(mode)),check=True)
