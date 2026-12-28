"""Narrow V6 grid and a broad, uniform two-charge scan on the actual plugin."""
import subprocess
import sys

import numpy as np

from bench_joint import NAMES
from bench import env
import split_pair

if __name__=='__main__':
    if len(sys.argv)>1:
        kind,name=sys.argv[1:]
        if kind=='broad':
            split_pair.RADII=np.arange(128,2048)*2.**-11
        split_pair.single(kind+'_'+name)
    else:
        for name in NAMES:
            for kind in ('pair','broad'):
                subprocess.run([sys.executable,__file__,kind,name],env=env(name),check=True)
