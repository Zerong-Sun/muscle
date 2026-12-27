"""Paired changes, windowed energy slopes and exact checkpoint checks."""
import csv,sys
from pathlib import Path
import numpy as np
d=Path(sys.argv[1])
def read(name):
    with (d/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def write(name,head,rows):
    with (d/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        w.writerows(rows)
labels='fixed packed ordered indexed shells'.split()
metrics='wall_s loop_s rss_bytes footprint_bytes instructions cycles'.split()
bench=read('bench')
by={r['label']+r['round']:r for r in bench}
assert len(bench)==len(by)==50
val={}
for v in labels:
    src=[by[v+str(i)] for i in range(10)]
    assert sorted(int(r['slot']) for r in src)==sorted(list(range(5))*2)
    val[v]=np.array([[float(r[k]) for k in metrics] for r in src])
    val[v][:,2:4]/=2**20
    assert (val[v]>0).all()
for i in range(10):
    assert all((d/f'time_{v}_{i}.csv').read_bytes()==(d/f'time_fixed_{i}.csv').read_bytes() for v in ('packed','ordered'))
units='wall_s loop_s rss_MiB footprint_MiB instructions cycles'
write('medians','label '+units,([v,*np.median(val[v],axis=0)] for v in labels))
comparisons=[]
for a,b in [('fixed','packed'),('packed','ordered'),('fixed','ordered'),('indexed','fixed'),('indexed','ordered'),('shells','ordered')]:
    for j,key in enumerate(units.split()):
        p=100*(1-val[b][:,j]/val[a][:,j])
        comparisons.append([a,b,key,*np.round(np.percentile(p,[25,50,75]),5),sum(p>0),round(float(np.median(val[a][:,j]/val[b][:,j])),6)])
write('paired','base target metric q25_pct_saved median_pct_saved q75_pct_saved wins median_ratio',comparisons)
ev=[read('order_'+v) for v in ('fixed','ordered')]
assert len(ev[0])==len(ev[1])==100
for i,(x,y) in enumerate(zip(*ev)):
    assert int(x['frame'])==i and all(x[k]==y[k] for k in x if k!='capacity_bytes')
    assert int(x['candidates'])>=int(x['active'])>0
    assert all(len(x[k])==64 for k in x if 'sha256' in k)
if len(sys.argv)>2 and sys.argv[2]=='bench':sys.exit(0)
assert all(r['threads']=='4' and r['deterministic']=='True' and r['steps']=='500000' and r['interval']=='250'
           and r['seed']=='101' and r['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857' for r in read('long_runs'))
assert [r['label'] for r in read('long_runs')]==['fixed','ordered']
comparisons=[]
for seed,threads in [(101,4),(202,1),(202,4),(303,1),(303,4)]:
    long=seed==101
    stem=lambda v:f'ns_{v}_101' if long else f'verify_{v}_{seed}_{threads}'
    data=[read(stem(v)) for v in ('fixed','ordered')]
    steps=500000 if long else 500
    stride=250 if long else 1
    for seq in data:
        assert [int(r['step']) for r in seq]==list(range(0,steps+1,stride))
        for r in seq:
            assert float(r['ps'])==.002*int(r['step']) or abs(float(r['ps'])-.002*int(r['step']))<1e-9
            assert abs(float(r['potential'])+float(r['kinetic'])-float(r['total']))<1e-8
            assert all(len(r[k])==64 for k in r if 'sha256' in k)
    count=[sum(a[k+'_sha256']!=b[k+'_sha256'] for a,b in zip(*data)) for k in ('x','v','f','ek')]
    comparisons.append([seed,threads,steps,stride,len(data[0]),*count])
    assert data[0]==data[1],(seed,threads,count)
write('identity','seed threads steps stride samples x_mismatch v_mismatch force_mismatch energy_mismatch',comparisons)
slopes=[]
for v in ('fixed','ordered'):
    seq=read(f'ns_{v}_101')
    t,e,kin=np.array([[float(r[k]) for r in seq] for k in ('ps','total','kinetic')])
    for start,end in [(0,1000),(0,50),(50,1000),(0,500),(500,1000)]+[(i,i+100) for i in range(0,1000,100)]:
        ix=(t>=start)&(t<=end)
        x=t[ix]; y=e[ix]
        b,a=np.polyfit(x,y,1)
        slopes.append([v,start,end,len(x),*[round(float(z),10) for z in (b,y[-1]-y[0],np.sqrt(np.mean((y-(a+b*x))**2)),np.ptp(y),np.mean(kin[ix]))]])
write('drift','label start_ps end_ps samples slope_kJ_mol_ps end_minus_start_kJ_mol detrended_rms_kJ_mol peak_to_peak_kJ_mol mean_kinetic_kJ_mol',slopes)
