"""V9 geometry, force/energy and single-pair audits. No runtime measurements."""
from pathlib import Path
import subprocess
import sys

import numpy as np

from long_fp import HERE, NAMES
from bench import env, src

with open('tiles.txt','x') as log:
    subprocess.run([sys.executable,src/'verify_tiles.py',*NAMES],stdout=log,check=True)
with np.load(src.parent/'results/v1/ns_stock_101.frames.npz') as frames:
    for i,x in enumerate(frames['x']):
        np.save(f'ns_stock_101_{25000*i}',x)
with open('audit.txt','x') as log:
    subprocess.run([sys.executable,src/'audit.py',*NAMES],stdout=log,check=True)
for name in NAMES:
    for kind in ('pair','broad'):
        subprocess.run([sys.executable,HERE/'pair_joint.py',kind,name],env=env(name),check=True)
