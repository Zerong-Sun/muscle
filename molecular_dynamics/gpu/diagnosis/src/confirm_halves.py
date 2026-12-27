"""Hold-out paired timings. Each of eight seeds is used once per variant."""
import csv
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'src'))
from bench import run

baseline='wg128-narrow-dual-wide-center-motion-rank'
variants=[baseline,baseline+'-packed16']
stage='repeat' if sys.argv[1:]==['--repeat'] else 'holdout'
Path(stage).mkdir()
with open(stage+'.csv','x') as f:
    writer=csv.writer(f)
    writer.writerow('round order seed variant steps wall_s loop_s init_s rss_MiB'.split())
    for i,seed in enumerate([303,404,505,606,707,808,909,1010]):
        if i==0:
            for variant in variants:
                run(variant,f'{stage}/r-1_{variant}',250,seed=seed)
        for j,variant in enumerate(variants if i%2==0 else variants[::-1]):
            result=run(variant,f'{stage}/r{i}_{variant}',5000,seed=seed)
            writer.writerow([i,j,seed,variant,5000,*result])
            f.flush()
