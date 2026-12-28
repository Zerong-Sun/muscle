"""Two seeds, two V8 implementations. Use archived V2 positions and velocities."""
import csv
from pathlib import Path
import subprocess
import sys

from bench_joint import select
from bench import env

here=Path(__file__).resolve().parent
with open('balanced.csv') as f:
    variants=select(list(csv.DictReader(f)))
for seed in ('101','202'):
    for v in variants:
        if Path(f'stability_{seed}_{v}.csv').exists():
            raise FileExistsError(v)
        print('Starting',seed,v,flush=True)
        subprocess.run([sys.executable,here/'stability.py',seed,v,'500000'],env=env(v),check=True)
        print('Completed',seed,v,flush=True)
