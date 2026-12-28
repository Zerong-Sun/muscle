"""Confirm the two V10 factors separately over 500 ps, using the pilot seeds."""
import subprocess
import sys
from pathlib import Path

from long_energy import SEEDS, V9, HERE, env

FACTORS = ('torque','impulse')


if __name__=='__main__':
    for seed in SEEDS[:3]:
        for arm in FACTORS:
            v = V9+'-'+arm
            path = Path(f'stability_{seed}_{v}.csv')
            if path.exists():
                raise FileExistsError(path)
            print('Starting',seed,arm,flush=True)
            subprocess.run([sys.executable,HERE/'stability.py',str(seed),v,'250000'],
                           env=env(v),check=True)
            print('Completed',seed,arm,flush=True)
