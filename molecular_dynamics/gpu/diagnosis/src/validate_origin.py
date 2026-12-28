"""Direct interaction audits and actual list checks, outside timed runs."""
import subprocess
import sys

import numpy as np

from bench_origin import NAMES, FAST, V11, src
from long_origin import HERE, env


if __name__=='__main__':
    with open('tiles.txt','x') as log:
        subprocess.run([sys.executable,src/'verify_tiles.py',*NAMES],stdout=log,check=True)
    with np.load(src.parent/'results/v1/ns_stock_101.frames.npz') as frames:
        for i,x in enumerate(frames['x']):
            np.save(f'ns_stock_101_{25000*i}',x)
    with open('audit.txt','x') as log:
        subprocess.run([sys.executable,src/'audit.py',*NAMES],stdout=log,check=True)
    for name in (FAST,V11):
        for kind in ('pair','broad'):
            subprocess.run([sys.executable,HERE/'pair_joint.py',kind,name],env=env(name),check=True)
