"""Rebuild quantiles, paired differences and source-level byte model. Run against a copy to verify."""
from pathlib import Path
import numpy as np
import csv,sys,collections
d=Path(sys.argv[1])
def read(name):
    with (d/name).open() as stream:return list(csv.DictReader(stream))
def write(name,cols,rows):
    with (d/name).open('w') as stream:
        w=csv.writer(stream,lineterminator='\n'); w.writerow(cols.split()); w.writerows(rows)
def series(name,column,n):
    data=collections.defaultdict(dict)
    for r in read(name):
        rep=int(r.get('rep',r.get('round')))
        row=data[r['variant']]
        assert rep not in row
        row[rep]=float(r[column])
    return {k:np.array([v[i] for i in range(n)]) for k,v in data.items()}
def quant(a):return np.round(np.percentile(a,[25,50,75]),6)
a=series('times.csv','ms',21)
assert len(a)==19
chain='dispatch iterate position wrap r2 mask geometry rsqrt lj ewald i_force full'.split()
rows=[]
previous=0
for k in chain:
    x=a[k]
    rows.append([k,*quant(x),*quant(x-previous)])
    previous=x
write('stages.csv','through q25_ms median_ms q75_ms paired_delta_q25_ms paired_delta_median_ms paired_delta_q75_ms',rows)
rows=[]
for name,col,n,ref in [('times.csv','ms',21,'full'),('extra.csv','ms',21,'indexed'),
                      ('ab/runs.csv','wall_s',6,'control'),('ab/runs.csv','loop_s',6,'control'),
                      ('md.csv','loop_s',4,'analytic'),('md.csv','force_s',4,'analytic'),
                      ('water.csv','usec/it',9,'base')]:
    data=series(name,col,n)
    for k,x in sorted(data.items()):
        assert np.all(np.isfinite(x)) and np.min(x)>0
        rows.append([name,col,k,n,*quant(x),ref,round(100*(np.median(x)/np.median(data[ref])-1),4),
                     int(np.sum(x<data[ref]))])
write('quantiles.csv','source metric variant n q25 median q75 reference pct_change_vs_reference faster_rounds',rows)
blocks=np.loadtxt(d/'blocks.csv',delimiter=',',skiprows=1,dtype=int)
assert len(blocks)==2217
_,_,g,h,j,v,l=blocks.T.sum(axis=1)
assert 0<l<=4*j<=4*h<=4*g and h<=v<=4*h
assert all(float(row['relative_l2'])<1e-5 for f in ['accuracy.csv','ab/check.csv','extra_check.csv'] for row in read(f))
assert len(read('ab/check.csv'))==8
items=[('index_mask',6,g),('xyzq',16,g),('epsilon',4,h),('sigma',4,j),('ewald_table',64,h),
       ('force_j_read',16,h),('force_j_write',16,h),('force_i_read_write',128,len(blocks))]
write('bytes.csv','array width_bytes events total_bytes MiB',
      [[k,w,count,w*count,round(w*count/2**20,5)] for k,w,count in items])
print('OpenMM groups, active, LJ, valid lanes, LJ lanes:',g,h,j,v,l)
print('logical bytes',sum(w*count for k,w,count in items))
symbols=collections.Counter()
for row in read('sample.csv'):symbols[row['exclusive_symbol']]+=int(row['samples'])
total=sum(symbols.values()); kernel=total-symbols['outside']
write('profile.csv','symbol count pct_of_all pct_of_kernel',([k,n,round(n*100/total,4),
      round(n*100/kernel,4) if k!='outside' else ''] for k,n in symbols.items()))
print('GROMACS kernel samples',kernel,'/',total)
