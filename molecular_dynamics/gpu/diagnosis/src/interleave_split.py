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

settings = {v:env(v) for v in (BASE, MAIN)}


def activate(v):
    os.environ['EW'] = settings[v]['EW']
    os.environ['VARIANT'] = v


def digest(ctx):
    state = ctx.getState(positions=True, velocities=True)
    x = state.getPositions(asNumpy=True)._value
    v = state.getVelocities(asNumpy=True)._value
    return hashlib.sha256(x.tobytes()+v.tobytes()).hexdigest()


def run():
    os.environ.update(settings[BASE])
    from run import context
    live = {}
    orders = [0,1]*16
    random.Random(97541).shuffle(orders)
    with np.load('initial_101.npz') as init:
        for name in (BASE,MAIN):
            activate(name)
            ctx, integrator, _ = context()
            ctx.setPositions(init['x'])
            ctx.setVelocities(init['v'])
            live[name] = ctx, integrator
    assert digest(live[BASE][0]) == digest(live[MAIN][0])
    with open('interleave.csv','x') as out:
        w = csv.writer(out)
        w.writerow('block order variant step loop_s total_kJ_mol xv_sha256'.split())
        for i,reverse in enumerate([0]+orders,-1):
            for j,name in enumerate((MAIN,BASE) if reverse else (BASE,MAIN)):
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
