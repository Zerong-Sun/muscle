"""Measure the selected path only after all mechanism runs have ended."""
from pathlib import Path
import subprocess
import sys

from bench_fp import batch
from validate_energy import NAMES, V9, V10, BASE, src

BATCHES = {'short': (101,5000), 'extended': (113,10000)}
LABEL = dict(zip(NAMES,['V2','V9','V10']))
LABEL[V9+'-kahan'] = 'Kahan'


if __name__ == '__main__':
    if len(sys.argv)>1:
        from interleave_split import run
        ref = NAMES[int(sys.argv[1])]
        run(V10,64,ref,'interleave_'+LABEL[ref]+'.csv')
    else:
        if not Path('ablate.log').read_text().endswith('Completed 303 impulse\n'):
            raise RuntimeError('Finish the 500 ps factor tests before benchmarking')
        for stage in BATCHES:
            batch(stage,NAMES,BATCHES)
        for i in (0,1):
            subprocess.run([sys.executable,__file__,str(i)],check=True)
        for mode in ('events','flags'):
            with open(mode+'.txt','x') as f:
                subprocess.run([sys.executable,src/'bench.py',mode,*NAMES],stdout=f,check=True)
        subprocess.run([sys.executable,src/'profile.py'],check=True)
