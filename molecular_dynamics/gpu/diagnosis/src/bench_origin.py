"""Four versions in balanced 10/20 ps blocks. No concurrent simulations."""
from itertools import permutations
from pathlib import Path
import subprocess
import sys

from bench_fp import batch
from long_origin import BASE, FAST, V9, V11
from bench import src, run

CM = V9+'-cm100'
NAMES = [BASE,FAST,CM,V11]
LABEL = dict(zip(NAMES,['V2','V10F','CM100','V11']))
BATCHES = {'short':(149,5000),'extended':(161,10000)}


def orders(stage):
    # Split permutations by parity. Each position is equally represented,
    # and a permutation and its reverse fall in the same batch.
    planned = []
    for p in permutations(range(4)):
        inversions = sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        if inversions%2 == int(stage=='extended'):
            planned.append(tuple(NAMES[i] for i in p))
    assert len(planned)==12 and all(p[::-1] in planned for p in planned)
    assert all(sum(p[i]==v for p in planned)==3 for i in range(4) for v in NAMES)
    return planned


if __name__=='__main__':
    if len(sys.argv)>1:
        from interleave_split import run as alternate
        ref = NAMES[int(sys.argv[1])]
        alternate(V11,64,ref,'alternate_'+LABEL[ref]+'.csv')
    else:
        for stage in BATCHES:
            batch(stage,NAMES,BATCHES,orders(stage))
        for i in (0,1,2):
            subprocess.run([sys.executable,__file__,str(i)],check=True)
        for mode in ('events','flags'):
            with open(mode+'.txt','x') as f:
                subprocess.run([sys.executable,src/'bench.py',mode,*NAMES],stdout=f,check=True)
        run(V9+'-nocm','disabled',1000,probe=True)
        subprocess.run([sys.executable,src/'profile.py'],check=True)
