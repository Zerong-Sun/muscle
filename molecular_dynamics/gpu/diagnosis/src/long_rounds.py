"""Matched 1 ns production checks for both scheduling policies."""
from pathlib import Path
import subprocess
import sys

from bench_rounds import BASE
from bench import env

here = Path(__file__).resolve().parent
for seed in ('101','202'):
    for policy in ('roundfar','roundgroup'):
        v = BASE+'-'+policy
        if Path(f'stability_{seed}_{v}.csv').exists():
            raise FileExistsError(v)
        print('Starting',seed,policy,flush=True)
        subprocess.run([sys.executable,here/'stability.py',seed,v,'500000'],env=env(v),check=True)
        print('Completed',seed,policy,flush=True)
