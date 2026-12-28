"""Independent matched 1 ns runs; compare with the existing V2 trajectories."""
from pathlib import Path
import sys
import subprocess

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]/'src'))
from bench import env

v = 'wg128-narrow-dual-wide-center-motion-rank-far8'
for seed in sys.argv[1:] or ['101', '202']:
    if Path(f'stability_{seed}_{v}.csv').exists():
        raise FileExistsError(seed)
    print('Starting', seed, flush=True)
    subprocess.run([sys.executable, here/'stability.py', seed, v, '500000'], env=env(v), check=True)
    print('Completed', seed, flush=True)
