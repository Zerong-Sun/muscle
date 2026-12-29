"""Read looping and PME execution times side by side, for exploratory selection only."""
from pathlib import Path
import csv
import sys
from statistics import mean


def rank(root):
    def load(name):
        with (root/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    rows=[x for x in load('second') if int(x['round'])>=0]
    modules=load('module')
    for arm in sorted(set(x['arm'] for x in rows),key=lambda a:mean(float(x['loop_s']) for x in rows if x['arm']==a)):
        m={x['module']:float(x['us_step']) for x in modules if x['variant']==arm}
        print(arm, *(round(mean(float(x[k]) for x in rows if x['arm']==arm),5) for k in ['loop_s','wall_s']),
              *(round(m.get('PME_'+k,0),2) for k in ['index','spread','fft','gather']),
              round(sum(v for k,v in m.items() if k.startswith('PME_')),2))


if __name__=='__main__':
    rank(Path(sys.argv[1] if len(sys.argv)>1 else '.'))
