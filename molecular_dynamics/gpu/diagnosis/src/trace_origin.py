"""GPU trajectories with sampled half-step centre-of-mass diagnostics."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys

import numpy as np

from long_origin import FAST, HERE, V9, SEEDS, env

PILOT = SEEDS[:3]
ARMS = ('cm100','carry100','central100','nocm','carry','central')
FIELDS = 'ps total_kJ_mol max_constraint_nm xv_sha256 vx vy vz Kcm_kJ_mol displacement_nm'


def variant(arm):
    return FAST if arm=='control' else V9+'-'+arm


def run(arm,seed,ps,tag):
    from run import context
    ctx,integ,_ = context()
    with np.load(f'initial_{seed}.npz') as data:
        ctx.setPositions(data['x'])
        ctx.setVelocities(data['v'])
    system = ctx.getSystem()
    masses = np.array([system.getParticleMass(i)._value for i in range(8867)])
    weights = masses/masses.sum()
    a,b,d = np.loadtxt('constraints.csv',delimiter=',',skiprows=1,unpack=True)
    a,b = a.astype(int),b.astype(int)
    energy = []
    peak = 0
    with open(f'{tag}_{arm}_{seed}.csv','x') as out:
        w = csv.writer(out)
        w.writerow(FIELDS.split())
        for i in range(ps*2+1):
            if i:
                integ.step(250)
            state = ctx.getState(energy=True,positions=True,velocities=True)
            x,v = (g(asNumpy=True)._value for g in (state.getPositions,state.getVelocities))
            if not i:
                x0 = x
            cm = weights@v
            error = abs(np.linalg.norm(x[a]-x[b],axis=1)-d).max()
            total = state.getPotentialEnergy()._value+state.getKineticEnergy()._value
            k = .5*masses.sum()*(cm@cm)
            dist = np.linalg.norm(weights@(x-x0))
            assert np.isfinite(error+total+k+dist)
            peak = max(peak,k)
            energy.append(total)
            w.writerow([.5*i,total,error,hashlib.sha256(x.tobytes()+v.tobytes()).hexdigest(),*cm,k,dist])
            out.flush()
    print(tag,arm,seed,ps,np.polyfit(np.arange(len(energy))*.0005,energy,1)[0],peak,dist,flush=True)


def batch(tag,arms,seeds,ps):
    for seed in seeds:
        for arm in arms:
            subprocess.run([sys.executable,__file__,arm,str(seed),str(ps),tag],env=env(variant(arm)),check=True)


if __name__=='__main__':
    if len(sys.argv)==5:
        run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
    elif sys.argv[1:] == ['screen']:
        batch('screen',ARMS,PILOT,200)
