"""V2, V8 and V9 in every order twice per batch. One fresh process per cell."""
import csv
from itertools import permutations
from pathlib import Path
import random
import subprocess
import sys

from long_fp import BASE, V8, V9, NAMES
from bench import run, src

BATCHES={'short':(77,5000),'extended':(89,10000)}
LABEL=dict(zip(NAMES,('V2','V8','V9')))


def batch(stage, names=NAMES, batches=BATCHES, orders=None):
    offset,steps=batches[stage]
    orders=list(permutations(names))*2 if orders is None else list(orders)
    random.Random(90721+offset).shuffle(orders)
    Path(stage).mkdir()
    with open(stage+'.csv','x') as f:
        w=csv.writer(f)
        w.writerow('round order seed variant steps wall_s loop_s init_s rss_MiB'.split())
        for i,order in enumerate([names]+orders,-1):
            n=250 if i<0 else steps
            seed=(offset+max(i,0))*101
            for j,v in enumerate(order):
                row=[i,j,seed,v,n,*run(v,f'{stage}/r{i}_{v}',n,seed)]
                w.writerow(row)
                f.flush()
                print(stage,*row,flush=True)


if __name__=='__main__':
    if len(sys.argv)>1:
        from interleave_split import run as interleave
        ref=NAMES[int(sys.argv[1])]
        interleave(V9,64,ref,'interleave_'+LABEL[ref]+'.csv')
    else:
        for stage in BATCHES:
            batch(stage)
        for i in (0,1):
            subprocess.run([sys.executable,__file__,str(i)],check=True)
        for mode in ('events','flags'):
            with open(mode+'.txt','x') as log:
                subprocess.run([sys.executable,src/'bench.py',mode,*NAMES],stdout=log,check=True)
        subprocess.run([sys.executable,src/'profile.py'],check=True)
