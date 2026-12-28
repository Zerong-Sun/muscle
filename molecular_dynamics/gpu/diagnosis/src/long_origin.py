"""Additional 1 ns V10F controls and paired V11 trajectories."""
from pathlib import Path
import subprocess
import sys

from confirm_energy import FAST, ALL
from long_energy import BASE, HERE, V9, env, launch

CHOSEN = 'bond100'
V11 = V9+'-'+CHOSEN
NEW = (909, 1010, 1111)
SEEDS = (*ALL, *NEW)


def controls():
    for s in NEW:
        if not Path(f'initial_{s}.npz').exists():
            subprocess.run([sys.executable,HERE/'long_fp.py','initial',str(s)],env=env(BASE),check=True)
    launch(FAST,NEW)


if __name__=='__main__':
    if sys.argv[1:] == ['controls']:
        controls()
