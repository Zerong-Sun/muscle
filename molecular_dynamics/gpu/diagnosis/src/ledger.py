"""Rebuild the timing index and the list of unsafe prediction cases."""
import csv
from pathlib import Path
from statistics import median

here=Path(__file__).resolve().parent
results=here.parent/'results'
v1='wg128-narrow-dual-wide-center'
v2=v1+'-motion-rank'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write_ledger(data,dst):
    with (dst/'failures.csv').open('x') as f:
        fields='seed start step model exceptions flagged_tiles unguarded_misses misses'.split()
        w=csv.DictWriter(f,fields,extrasaction='ignore')
        w.writeheader()
        for row in read(results/'v2/predict.csv'):
            if int(row['unguarded_misses']):
                w.writerow(row)
    with (dst/'timings.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow('stage source control test metric pairs wins median_saving_pct min_pct max_pct'.split())
        def record(stage,path,source,control):
            groups={}
            for r in read(path):
                if 'stage' in r and r['stage']!=stage:
                    continue
                group=groups.setdefault(r['variant'],{})
                assert r['round'] not in group
                group[r['round']]=r
            ref=groups[control]
            for name in sorted(groups):
                if name==control or (control.endswith('-splitall') and name==v2):
                    continue
                g=groups[name]
                assert ref.keys()==g.keys()
                for metric in ('wall_s','loop_s'):
                    delta=[100*(1-float(g[i][metric])/float(ref[i][metric])) for i in ref]
                    w.writerow([stage,source,control,name,metric,len(delta),sum(d>0 for d in delta),
                                median(delta),min(delta),max(delta)])
        record('screen',here.parents[1]/'results/v1/screen.csv','../../../results/v1/screen.csv','stock')
        record('motion',results/'v2/motion_bench.csv','../v2/motion_bench.csv',v1)
        for stage in ('trial','check','halves','holdout','repeat'):
            filename=stage+'.csv'
            if not (data/filename).exists():continue
            record(stage,data/filename,filename,v2)
            if stage in ('trial','check','halves'):
                record(stage,data/filename,filename,v2+'-splitall')
