"""Single-factor trajectories. Match 0.5 ps energy sampling at both step sizes."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys

import numpy as np

from long_energy import SEEDS, V9, env

ARMS = ['torque', 'impulse', 'both', 'quotient', 'raw', 'kahan', 'tight', 'loose', 'half']


def simulate(arm, seed, ps):
    from run import context
    ctx, integ, _ = context()
    fs = 1 if arm in ('half','half10') else 2
    tol = {'tight': 1e-7, 'loose': 1e-4}.get(arm, 1e-6)
    integ.setStepSize(fs*.001)
    integ.setConstraintTolerance(tol)
    with np.load(f'initial_{seed}.npz') as start:
        ctx.setPositions(start['x'])
        ctx.setVelocities(start['v'])
    a,b,d = np.loadtxt('constraints.csv', delimiter=',', skiprows=1, unpack=True)
    a,b = a.astype(int),b.astype(int)
    with open(f'screen_{arm}_{seed}.csv','x') as f:
        w = csv.writer(f)
        w.writerow('ps,total_kJ_mol,max_constraint_nm,xv_sha256'.split(','))
        series = []
        for i in range(2*ps+1):
            if i:
                integ.step(500//fs)
            st = ctx.getState(energy=True, positions=True, velocities=True)
            x,v = [getter(asNumpy=True)._value for getter in (st.getPositions,st.getVelocities)]
            error = np.max(np.abs(np.linalg.norm(x[a]-x[b],axis=1)-d))
            e = st.getPotentialEnergy()._value+st.getKineticEnergy()._value
            assert np.isfinite(e+error)
            series.append(e)
            w.writerow([i*.5,e,error,hashlib.sha256(x.tobytes()+v.tobytes()).hexdigest()])
            f.flush()
        print(arm,seed,ps,np.polyfit(np.arange(len(series))*.0005,series,1)[0],flush=True)


if __name__ == '__main__':
    if len(sys.argv) == 4:
        simulate(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1:] == ['half10']:
        from long_energy import V10
        for seed in SEEDS[:3]:
            subprocess.run([sys.executable,__file__,'half10',str(seed),'100'],env=env(V10),check=True)
    elif len(sys.argv) == 1:
        for seed in SEEDS[:3]:
            for arm in ARMS:
                v = V9 if arm in ('tight','loose','half') else V9+'-'+arm
                subprocess.run([sys.executable,__file__,arm,str(seed),'100'],env=env(v),check=True)
