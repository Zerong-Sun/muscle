"""Replay identical water states on each GPU path. Measure forbidden impulse components."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from long_energy import SEEDS, V9, env

MODES = ['control','raw','torque','impulse','both','quotient','kahan']
COUNT = 128
FIELDS = 'momentum torque translation rotation coordinate'.split()


def snapshot(ctx):
    s = ctx.getState(positions=True,velocities=True)
    return s.getPositions(asNumpy=True)._value, s.getVelocities(asNumpy=True)._value


def generate(folder):
    from run import context
    ctx, integ, _ = context()
    for seed in SEEDS[:3]:
        with np.load(f'initial_{seed}.npz') as state:
            ctx.setPositions(state['x'])
            ctx.setVelocities(state['v'])
        ctx.setStepCount(0)
        for i in range(COUNT):
            integ.step(2)
            np.save(folder/f'{seed}_{i}',np.array(snapshot(ctx)))


def measure(m, x, v, f, x1, v1):
    # Units: Da, nm, ps. Subtract the force kick in float64. Residues
    # include kick rounding, constraints, and conversion back to velocities.
    free = v+.002*f/m
    dp = m*(v1-free)
    com = lambda a: (m*a).sum(axis=1,keepdims=True)/m.sum()
    r = x-com(x)
    angular = lambda p: np.cross(r,p).sum(axis=1)
    tensor = r.transpose(0,2,1)@(m*r)
    inertia = np.eye(3)*np.trace(tensor,axis1=1,axis2=2)[:,None,None]-tensor
    omega = np.linalg.solve(inertia,angular(m*free)[...,None])[...,0]
    p = dp.sum(axis=1)
    tau = angular(dp)
    rms = lambda a: np.sqrt(np.mean(np.sum(a*a,axis=-1)))
    return rms(p),rms(tau),np.sum(p*com(free)[:,0]),np.sum(tau*omega),rms(x1-x-.002*v1)


def replay(folder,mode,isolated):
    from run import context
    ctx, integ, _ = context(remove_cm=not isolated)
    prefix = "isolated" if isolated else "replay"
    n = ctx.getSystem().getNumParticles()
    water = np.arange(584,n).reshape(-1,3)
    masses = np.array([ctx.getSystem().getParticleMass(i)._value for i in range(n)])
    m = masses[water[:1],None]
    assert np.all(masses[water,None]==m) and m[0,0,0]>15 and m[0,1,0]==m[0,2,0]
    with open(f'{prefix}_{mode}.csv','x') as out:
        w = csv.writer(out)
        w.writerow(['seed','frame','source_hash','max_write_nm','input_hash','force_hash','output_hash',*FIELDS])
        sha = lambda a: hashlib.sha256(a.tobytes()).hexdigest()
        for seed in SEEDS[:3]:
            for i in range(COUNT):
                state = np.load(folder/f'{seed}_{i}.npy')
                ctx.setPositions(state[0])
                ctx.setVelocities(state[1])
                ctx.setStepCount(1)  # reset the counter independently of frame order
                x,v = snapshot(ctx)
                # Periodic cell offsets may round when uploaded to the device.
                dx = np.max(np.abs(x-state[0]))
                assert dx < 2e-6 and np.array_equal(state[1],v)
                f = ctx.getState(forces=True).getForces(asNumpy=True)._value
                integ.step(1)
                x1,v1 = snapshot(ctx)
                metrics = measure(m,*(a[water] for a in (x,v,f,x1,v1)))
                assert np.isfinite(metrics).all()
                w.writerow([seed,i,sha(state),dx,sha(np.array([x,v])),sha(f),sha(np.array([x1,v1])),*metrics])


if __name__ == '__main__':
    if len(sys.argv)==4:
        path,arm = Path(sys.argv[1]),sys.argv[2]
        if arm=='generate':
            generate(path)
        else:
            replay(path,arm,sys.argv[3]=='isolated')
    else:
        variant_set = sys.argv[1] if len(sys.argv)>1 else 'replay'
        assert variant_set in ('replay','isolated')
        with tempfile.TemporaryDirectory() as td:
            for arm in ['generate',*MODES]:
                variant = V9 if arm in ('generate','control') else V9+'-'+arm
                print(arm,flush=True)
                subprocess.run([sys.executable,__file__,td,arm,variant_set],env=env(variant),check=True)
