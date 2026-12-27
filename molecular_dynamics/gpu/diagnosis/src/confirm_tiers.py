"""Fresh seed pairs with alternating order. Each process includes startup and exit."""
import csv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'src'))
from bench import run

baseline='wg128-narrow-dual-wide-center-motion-rank'
test=baseline+'-tierfusel'
stage=sys.argv[1]
control,seeds,steps={
    'radius':(baseline,range(1111,1717,101),2000),
    'confirm':(baseline,range(303,1111,101),5000),
    'control':(test+'all',range(303,909,101),2000),
    'repeat':(baseline,range(303,1111,101),5000),
}[stage]
variants=[control,test]
if stage=='radius':variants.insert(1,baseline+'-tierfuse')
Path(stage).mkdir()
with open(stage+'.csv','x') as f:
    w=csv.writer(f)
    w.writerow('round order seed variant steps wall_s loop_s init_s rss_MiB'.split())
    for v in variants:
        run(v,f'{stage}/r-1_{v}',250,seed=seeds[0])
    for i,seed in enumerate(seeds):
        # Use all six permutations for the three-way radius comparison.
        split=i//2 if stage=='radius' else 0
        order=variants[split:]+variants[:split]
        for j,v in enumerate(order if i%2==0 else order[::-1]):
            data=run(v,f'{stage}/r{i}_{v}',steps,seed=seed)
            w.writerow([i,j,seed,v,steps,*data])
            f.flush()
            print(i,seed,v,data[:2],flush=True)
