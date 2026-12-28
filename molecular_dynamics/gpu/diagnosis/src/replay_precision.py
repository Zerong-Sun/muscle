"""Paired full-force evaluations at fixed high parts with and without live low parts."""
from pathlib import Path
import os
import subprocess
import sys
import numpy as np
from trace_origin import env,variant,PILOT

TRIALS=('bond100','local','realspace','mesh','allforce','tight','sync','close')
STEPS=(1,250,500)


def collect():
    from run import context
    coord=[]
    for seed in PILOT:
        c,i,_=context()
        with np.load(f'initial_{seed}.npz') as state:
            c.setPositions(state['x'])
            c.setVelocities(state['v'])
        os.environ['MD_REPORT']='1'
        last=0
        for n in STEPS:
            i.step(n-last)
            last=n
            x=c.getState(positions=True).getPositions(asNumpy=True)._value
            coord.append(x)
        del os.environ['MD_REPORT']
        del c,i
    np.savez_compressed('sample.npz',coord=coord)


def evaluate(arm):
    from run import context
    ref=arm=='reference'
    with np.load('sample.npz') as data:
        x=data['coord']
    high=x.astype(np.float32).astype(float)
    out={}
    for name,inputs in [('high',high),('full',x)]:
        c,i,_=context(reference=ref)
        if name=='full' and not ref:
            os.environ['MD_UPLOAD']='1'
        force=[]
        energy=[]
        for pos in inputs:
            c.setPositions(pos)
            st=c.getState(forces=True,energy=True)
            force.append(st.getForces(asNumpy=True)._value)
            energy.append(st.getPotentialEnergy()._value)
        out[name]=force
        out['energy_'+name]=energy
        os.environ.pop('MD_UPLOAD',None)
        del c,i
    np.savez_compressed(f'read_{arm}.npz',**out)


if __name__=='__main__':
    if sys.argv[1:]==['collect']:
        collect()
    elif sys.argv[1:]:
        evaluate(sys.argv[1])
    else:
        for mode in ['collect','reference',*TRIALS]:
            print(mode,flush=True)
            name=variant('bond100' if mode=='collect' else mode)
            subprocess.run([sys.executable,__file__,mode],env=env('stock' if mode=='reference' else name),check=True)
