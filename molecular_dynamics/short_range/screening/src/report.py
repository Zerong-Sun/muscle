"""Recompute every summary from the archived data (stdlib and NumPy)."""
from pathlib import Path
import csv,sys,collections
import numpy as np
d=Path(sys.argv[1])
def read(file):
    with (d/file).open() as f:return list(csv.DictReader(f))
def write(file,header,rows):
    with (d/file).open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
def group(file,name,value):
    g=collections.defaultdict(list)
    for r in read(file):g[r[name]].append(float(r[value]))
    return {k:np.array(a) for k,a in g.items()}
def q(x):return np.round(np.percentile(x,[25,50,75]),6)
stats=[]
for filename in ['bench.csv','ablate.csv']:
    if not (d/filename).exists():continue
    for metric in ['wall_s','loop_s']+(['max_rss_bytes'] if filename=='bench.csv' else []):
        g=group(filename,'label',metric)
        for ref in ['indexed','strict']+(['allbins'] if filename=='ablate.csv' else []):
            for name,v in g.items():
                diff=100*(v/g[ref]-1)
                stats.append([filename,metric,name,ref,len(v),*q(v),*q(diff),int((diff<0).sum())])
write('performance.csv','source metric name paired_reference rounds q25 median q75 pct_q25 pct_median pct_q75 wins',stats)
g=group('stages.csv','variant','ms')
rows=[]
for labels in [('mask','any','branch_bit','geometry'),('indexed_mask','indexed_any','indexed_branch_bit','indexed_geometry')]:
    prev=0
    for name in labels:
        v=g[name]
        rows.append([name,*q(v),*q(v-prev)])
        prev=v
write('breakdown.csv','label q25_ms median_ms q75_ms delta_q25_ms delta_median_ms delta_q75_ms',rows)
out=[]
for name in ['original','shuffled','chunk256','sorted']:
    rows=[r for r in read('replay.csv') if r['order']==name]
    out.append([name,rows[0]['groups'],rows[0]['valid'],rows[0]['transitions'],
                *[round(np.median([float(x['ms']) for x in rows if int(x['branch'])==b]),6) for b in range(2)]])
write('ordering.csv','order groups active flips branchless_ms branch_ms',out)
out=[]
for name in ['indexed','strict','thin','dual','allbins','shells']:
    a=np.genfromtxt(d/f'audit_{name}.csv',delimiter=',',skip_header=1)
    assert a.shape==(100,14)
    actual=a[:96]
    v,h,t,p=actual[:,1:5].mean(0)
    out.append([name,*np.round([v,h,v-h,t,t/v,p/(4*v)],6),*np.sum(a[:,5:8],0).astype(int),
                *a[:,8:11].max(0),*np.nansum(a[:,11:13],0).astype(int),np.nanmax(a[:,13])])
write('pairs.csv','variant visits active empty flips flip_fraction useful_lane_fraction duplicates lost extra max_relative_force max_abs_force max_abs_energy missed_vs_double additional_vs_double max_boundary_nm',out)
out=[]
for label in ['dual04','dual07','dual10','shells']:
    a=np.array([[int(r[c]) for c in 'outer_refresh inner_refresh outer_groups visited active'.split()]
                for r in read('trace.csv') if r['name']==label])
    out.append([label,len(a),*a[:,:2].sum(0),*np.round(a[:,2:].mean(0),2),round(100*(1-a[:,3].sum()/a[:,2].sum()),4)])
write('lists.csv','name calls outer_builds inner_builds mean_outer mean_visited mean_active avoided_pct',out)
if not all((d/f'long_{k}_{s}.csv').is_file() for k in ('indexed','shells') for s in (101,202,303)):sys.exit()
out=[];slopes={}
for k in ('indexed','shells'):
    slopes[k]=[]
    for seed in (101,202,303):
        x=np.loadtxt(d/f'long_{k}_{seed}.csv',delimiter=',',skiprows=1)
        t,e=x[:,1],x[:,4]
        if len(t)!=501:sys.exit()
        assert np.isfinite(x).all() and np.allclose(np.arange(501)*.1,t)
        def fit(start,end):
            section=(t>=start)&(t<=end)
            return np.polyfit(t[section],e[section],1)
        s,b=fit(0,50)
        windows=[fit(a,z)[0] for a,z in [(5,50),(0,25),(25,50),*[(i,i+10) for i in range(0,50,10)]]]
        slopes[k].append([s,*windows])
        out.append([k,seed,*np.round([s,*windows,np.std(e-b-s*t),e[-1]-e[0],max(abs(e-e[0]))],9)])
write('drift.csv','name seed slope_0_50 slope_5_50 slope_0_25 slope_25_50 slope_0_10 slope_10_20 slope_20_30 slope_30_40 slope_40_50 rms delta_E max_abs_delta_E',out)
rows=[]
for j,period in enumerate(['0-50','5-50','0-25','25-50','0-10','10-20','20-30','30-40','40-50']):
    a,b=(np.array(slopes[k])[:,j] for k in ['indexed','shells'])
    delta=b-a
    margin=4.30265273*delta.std(ddof=1)/np.sqrt(3)
    rows.append([period,*np.round([a.mean(),b.mean(),np.mean(abs(a)),np.mean(abs(b)),delta.mean(),delta.mean()-margin,delta.mean()+margin],9)])
write('paired.csv','ps indexed_mean shells_mean indexed_MAE_slope shells_MAE_slope paired_delta low95 high95',rows)
