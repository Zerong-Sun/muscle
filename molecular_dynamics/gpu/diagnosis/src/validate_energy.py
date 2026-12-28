"""Recheck lists and direct interactions separately from performance."""
from pathlib import Path
import subprocess
import sys

import numpy as np

from long_energy import BASE, HERE, V9, V10, env
from bench import src

NAMES = [BASE,V9,V10]
AUDIT = [*NAMES,V9+'-kahan']


if __name__ == '__main__':
    if sys.argv[1:]==['fast']:
        from confirm_energy import FAST
        AUDIT = [V9,FAST]
    with open('tiles.txt','x') as log:
        subprocess.run([sys.executable,src/'verify_tiles.py',*AUDIT],stdout=log,check=True)
    with np.load(src.parent/'results/v1/ns_stock_101.frames.npz') as frames:
        for i,x in enumerate(frames['x']):
            np.save(f'ns_stock_101_{25000*i}',x)
    with open('audit.txt','x') as log:
        subprocess.run([sys.executable,src/'audit.py',*AUDIT],stdout=log,check=True)
    for name in AUDIT if sys.argv[1:]==['fast'] else [V9,V10]:
        for kind in ('pair','broad'):
            subprocess.run([sys.executable,HERE/'pair_joint.py',kind,name],env=env(name),check=True)
