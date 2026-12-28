"""Matched 1 ns trajectories. Reuse 101/202 controls and add three fresh triples."""
from pathlib import Path
import subprocess
import sys

import numpy as np

from bench_rounds import BASE
from bench import env

V8=BASE+'-even7'
V9=BASE+'-fp7'
NAMES=[BASE,V8,V9]
SEEDS=(101,202,303,404,505)
HERE=Path(__file__).resolve().parent


def initial(seed):
    from run import context, u
    ctx,_,_=context()
    ctx.setVelocitiesToTemperature(300*u.kelvin,seed)
    ctx.applyVelocityConstraints(1e-6)
    state=ctx.getState(positions=True,velocities=True)
    with open(f'initial_{seed}.npz','xb') as out:
        np.savez(out,x=state.getPositions(asNumpy=True)._value,
                 v=state.getVelocities(asNumpy=True)._value)


def simulations(mode):
    if mode=='controls':
        for i,seed in enumerate(SEEDS[2:]):
            yield from ((seed,v) for v in ([BASE,V8] if i%2==0 else [V8,BASE]))
    elif mode=='test':
        yield from ((seed,V9) for seed in SEEDS)
    else:
        raise ValueError(mode)


if __name__=='__main__':
    if sys.argv[1]=='initial':
        initial(int(sys.argv[2]))
    else:
        for seed,v in simulations(sys.argv[1]):
            if not Path(f'initial_{seed}.npz').exists():
                assert sys.argv[1]=='controls'
                subprocess.run([sys.executable,__file__,'initial',str(seed)],env=env(BASE),check=True)
            if Path(f'stability_{seed}_{v}.csv').exists():
                raise FileExistsError(v)
            print('Starting',seed,v,flush=True)
            subprocess.run([sys.executable,HERE/'stability.py',str(seed),v,'500000'],env=env(v),check=True)
            print('Completed',seed,v,flush=True)
