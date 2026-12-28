"""Interleave two live contexts, each with one uninterrupted trajectory.

Only the 250 integration steps and synchronous energy query are timed.
The extra state read for a coordinate/velocity digest is outside that interval.
"""
import csv
import hashlib
import os
from pathlib import Path
import random
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'src'))
from bench import env
from split_report import BASE, MAIN

def digest(ctx):
    state = ctx.getState(positions=True, velocities=True)
    x = state.getPositions(asNumpy=True)._value
    v = state.getVelocities(asNumpy=True)._value
    return hashlib.sha256(x.tobytes()+v.tobytes()).hexdigest()


def run(candidate=MAIN, pairs=32, control=BASE, output='interleave.csv'):
    settings = {v:env(v) for v in (control, candidate)}

    from energy import OPTIONS
    switches = {'EW','VARIANT'} | set().union(*OPTIONS.values())

    def activate(v):
        for key in switches:
            if key in settings[v]:
                os.environ[key] = settings[v][key]
            else:
                os.environ.pop(key, None)

    assert pairs>0 and pairs%2==0
    os.environ.update(settings[control])
    from run import context
    live = {}
    orders = [0,1]*(pairs//2)
    random.Random(97541).shuffle(orders)
    with np.load('initial_101.npz') as init:
        for name in (control,candidate):
            activate(name)
            ctx, integrator, _ = context()
            ctx.setPositions(init['x'])
            ctx.setVelocities(init['v'])
            live[name] = ctx, integrator
    assert digest(live[control][0]) == digest(live[candidate][0])
    with open(output,'x') as out:
        w = csv.writer(out)
        w.writerow('block order variant step loop_s total_kJ_mol xv_sha256'.split())
        for i,reverse in enumerate([0]+orders,-1):
            for j,name in enumerate((candidate,control) if reverse else (control,candidate)):
                activate(name)
                ctx, integrator = live[name]
                start = perf_counter()
                integrator.step(250)
                state = ctx.getState(energy=True)
                total = state.getKineticEnergy()._value + state.getPotentialEnergy()._value
                elapsed = perf_counter()-start
                assert np.isfinite(total)
                w.writerow([i,j,name,(i+2)*250,elapsed,total,digest(ctx)])
                out.flush()


if __name__=='__main__':
    run()
