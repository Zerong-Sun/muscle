"""Matched initial positions and velocities, two seeds, no timing measurements."""
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'src'))
from bench import env

base = 'wg128-narrow-dual-wide-center'
candidate = base+'-motion-rank'


def simulate(seed, name, steps):
    from run import context, u
    ctx, integ, _ = context()
    start = Path(f'initial_{seed}.npz')
    if name == base:
        ctx.setVelocitiesToTemperature(300*u.kelvin, seed)
        ctx.applyVelocityConstraints(1e-6)
        state = ctx.getState(positions=True, velocities=True)
        np.savez(start, x=state.getPositions(asNumpy=True)._value,
                 v=state.getVelocities(asNumpy=True)._value)
    with np.load(start) as init:
        ctx.setPositions(init['x'])
        ctx.setVelocities(init['v'])
    a,b,d = np.loadtxt('constraints.csv', delimiter=',', skiprows=1, unpack=True)
    a,b = a.astype(int),b.astype(int)
    with open(f'stability_{seed}_{name}.csv','w') as out:
        w = csv.writer(out)
        w.writerow('ps,total_kJ_mol,max_constraint_nm,xv_sha256'.split(','))
        for k in range(0,steps+1,250):
            if k:
                integ.step(250)
            state = ctx.getState(energy=True, positions=True, velocities=True)
            x = state.getPositions(asNumpy=True)._value
            v = state.getVelocities(asNumpy=True)._value
            error = np.abs(np.linalg.norm(x[a]-x[b], axis=1)-d).max()
            total = state.getPotentialEnergy()._value+state.getKineticEnergy()._value
            assert np.isfinite(total+error)
            w.writerow([k*.002,total,error,hashlib.sha256(x.tobytes()+v.tobytes()).hexdigest()])


if len(sys.argv)==4:
    simulate(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
else:
    steps = int(sys.argv[1]) if len(sys.argv)>1 else 50000
    assert steps>0 and steps%250==0
    with open('stability.csv','w') as out:
        w=csv.writer(out)
        w.writerow('seed variant ps slope_kJ_mol_ns residual_rms_kJ_mol max_constraint_nm start_sha256'.split())
        for seed in (101,202):
            starts=set()
            for name in [base,candidate]:
                subprocess.run([sys.executable,__file__,str(seed),name,str(steps)],env=env(name),check=True)
                rows=list(csv.DictReader(open(f'stability_{seed}_{name}.csv')))
                start=rows[0]['xv_sha256']
                starts.add(start)
                t,e,err=np.array([[float(r[k]) for r in rows] for k in ('ps','total_kJ_mol','max_constraint_nm')])
                line=np.polyfit(t/1000,e,1)
                w.writerow([seed,name,t[-1],line[0],np.std(e-np.polyval(line,t/1000)),err.max(),start])
                out.flush()
            assert len(starts)==1
