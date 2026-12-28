"""Two independent batches of matched, reversed 5-way runs on the physical GPU."""
import csv
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'src'))
from bench import run

BASE = 'wg128-narrow-dual-wide-center-motion-rank'
NAMES = [BASE]+[BASE+'-'+s for s in ['far8wide','roundmark','roundfar','roundgroup']]


def batch(stage, variants=NAMES, start=27):
    offset = {'balanced':start,'holdout':start+10}[stage]
    rng = random.Random(821+offset)
    assert len(variants)==5
    order = variants.copy()
    rng.shuffle(order)
    Path(stage).mkdir()
    with open(stage+'.csv','x') as f:
        w = csv.writer(f)
        w.writerow('round order seed variant steps wall_s loop_s init_s rss_MiB'.split())
        # Five cyclic permutations and their reversals. Each variant is
        # measured twice in each position. No simultaneous simulations.
        for i in range(-1,10):
            seed = (offset+max(i,0))*101
            n = 250 if i==-1 else 5000
            k = max(i,0)//2
            names = order[k:]+order[:k]
            for j,name in enumerate(names if i%2==0 else names[::-1]):
                row = [i,j,seed,name,n,*run(name,f'{stage}/r{i}_{name}',n,seed=seed)]
                w.writerow(row)
                f.flush()
                print(*row,flush=True)


if __name__=='__main__':
    batch(sys.argv[1])
