"""V8 five-way production benchmarks, matched on seed and balanced on order."""
from bench_rounds import BASE, batch
from joint import MODES

NAMES=[BASE]+[BASE+'-'+s for s in MODES]
LABEL=dict(zip(NAMES,('V2',*MODES)))

def select(rows):
    import statistics
    # Freeze the primary and the derivative control on the first batch only.
    t={(int(r['round']),r['variant']):float(r['wall_s']) for r in rows}
    def relative(name):
        return statistics.median(t[i,name]/t[i,BASE] for i in range(10))
    return [min(NAMES[1:4],key=relative),NAMES[-1]]


def confirm():
    import csv
    import random
    from pathlib import Path
    from bench import run
    with open('balanced.csv') as f:
        best,control=select(list(csv.DictReader(f)))
    print('Selected',best,control,flush=True)
    Path('confirm').mkdir()
    order=[0,1]*5
    random.Random(79183).shuffle(order)
    with open('confirm.csv','x') as f:
        w=csv.writer(f)
        w.writerow('round order seed variant steps wall_s loop_s init_s rss_MiB'.split())
        for i,reverse in enumerate([0]+order,-1):
            seed=(67+max(i,0))*101
            n=250 if i<0 else 10000
            for j,v in enumerate([best,BASE] if reverse else [BASE,best]):
                row=[i,j,seed,v,n,*run(v,f'confirm/r{i}_{v}',n,seed=seed)]
                w.writerow(row)
                f.flush()
                print(*row,flush=True)


if __name__=='__main__':
    for stage in ('balanced','holdout'):
        batch(stage,NAMES,47)
