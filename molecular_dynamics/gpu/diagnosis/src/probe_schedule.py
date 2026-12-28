"""Compare scheduling variants on fresh OpenCL contexts before formal timing."""
from pathlib import Path
import subprocess
import sys

from long_energy import V9, V10, env, HERE
from bench import src

OPTIONS = [V10]+[V9+'-'+s for s in ['register','joined','compact']]


if __name__=='__main__':
    for v in OPTIONS:
        print(v,flush=True)
        subprocess.run([sys.executable,HERE/'stability.py','101',v,'10000'],env=env(v),check=True)
        Path(f'stability_101_{v}.csv').rename(f'pilot_{v}.csv')
    for mode in ('events','flags'):
        with open(mode+'.txt','x') as f:
            subprocess.run([sys.executable,src/'bench.py',mode,*OPTIONS],stdout=f,check=True)
    subprocess.run([sys.executable,src/'profile.py'],check=True)
