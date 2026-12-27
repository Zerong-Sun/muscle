"""Recompute every table from raw CPU measurements and the versioned ordered baseline."""
import sys,csv,json,math
from pathlib import Path
import numpy as np
src=Path(__file__).resolve().parent
base=src.parents[1]/'ordered/results/v1'
d=Path(sys.argv[1])
labels='ordered scalar simd wide stream scratch reuse block'.split()
def read(name,folder=d):
    with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def save(name,head,data):
    with (d/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for row in data:w.writerow([round(float(x),9) if isinstance(x,(float,np.floating)) else x for x in row])
def timing(name,variants,prefix,steps):
    rows=read(name)
    rounds=8 if name=="bench" else 6
    assert len(rows)==rounds*len(variants)
    by={(r['label'],int(r['round'])):r for r in rows}
    raw={}
    for v in variants:
        runs=[by[v,i] for i in range(rounds)]
        assert sorted(int(r['slot']) for r in runs)==sorted(list(range(len(variants)))*(rounds//len(variants)))
        vs=np.array([[float(r[k]) for k in 'wall_s loop_s rss_bytes footprint_bytes instructions cycles'.split()] for r in runs])
        vs[:,2:4]/=2**20
        assert (vs>0).all() and (vs[:,0]>vs[:,1]).all()
        raw[v]=vs
        for i in range(rounds):
            file=d/f'{prefix}_{v}_{i}.csv'
            assert file.read_bytes()==(d/f'{prefix}_ordered_{i}.csv').read_bytes()
            trace=read(file.stem)
            assert [int(r['step']) for r in trace]==list(range(0,steps+1,250))
            assert all(float(r['total'])==float(q['total']) for r,q in zip(trace,ref))
    metrics='wall_s loop_s rss_MiB footprint_MiB instructions cycles'
    save(name+'_medians','variant '+metrics,[[v,*np.median(x,axis=0)] for v,x in raw.items()])
    pairs=[('ordered',v) for v in variants[1:]]
    if name=='bench':pairs += [('scalar','simd'),('simd','wide'),('wide','reuse'),('stream','scratch'),('scratch','block')]
    if name=='confirm':pairs += [('plain','scratch')]
    diff=[]
    for a,b in pairs:
        for col,m in enumerate(metrics.split()):
            saved=100*(1-raw[b][:,col]/raw[a][:,col])
            diff.append([a,b,m,*np.percentile(saved,[25,50,75]),int(sum(saved>0)),*saved])
    save(name+'_paired','reference target metric q25_saved_pct median_saved_pct q75_saved_pct wins '+' '.join('round'+str(i) for i in range(rounds)),diff)
ref=read('ns_ordered_101',base)
assert len(ref)==2001
assert read('masks')==[dict(masks='16',lengths='65',repeats='32',cases='33280',failures='0')]
assert read('order_ordered')==read('order_ordered',base)
stats=[]; masks=[]
for v in labels+['plain']:
    rows=read('order_'+v)
    assert len(rows)==100
    assert read('verify_'+v)==ref[:5]
    for r,b in zip(rows,read('order_ordered')):
        assert all(r[k]==b[k] for k in b),(v,r['frame'])
        if v=='ordered':continue
        assert int(r['active'])<=int(r['tested'])<=int(r['candidates'])
        assert int(r['scanned'])<=int(r['candidates'])
    def total(k):return sum(int(r[k]) for r in rows[:96]) if k in rows[0] else 0
    k,a,p=[total(col) for col in ('candidates','active','pairs')]
    n=total('tested') if v!='ordered' else k
    rejected=k-n
    extra=total('rebuilt_groups') if v in ('scalar','simd','wide','stream','scratch','plain') else 0
    stats.append([v,k/96,a/96,p/96,n/96,rejected/96,100*rejected/k,100*rejected/(k-a),
                  400*rejected/(4*k-p),total('scanned')/96,extra/96,100*(rejected-extra)/k,
                  total('capacity_bytes')/96/2**20,total('view_capacity_bytes')/96/2**20])
    if v not in ('ordered','scalar','plain'):
        vals=[total('mask_'+str(i)) for i in range(16)]
        assert min(vals)>0
        masks.extend([v,format(i,'04b'),j,100*j/sum(vals)] for i,j in enumerate(vals))
save('geometry','variant outer_groups active_groups valid_lanes tested_groups skipped_groups skipped_pct empty_removed_pct invalid_lanes_removed_pct scanned_groups added_3d_groups net_saved_vs_force_pct outer_capacity_MiB view_capacity_MiB',stats)
save('histogram','variant mask occurrences share_pct',masks)
timing('bench',labels,'time',500)
live=[]
for v in ['ordered','simd','wide','scratch','reuse','block']:
    raw=read('trace_'+v)
    assert len(raw)==1006 and read('verify_trace_'+v)==ref[:5]
    for i,(r,o) in enumerate(zip(raw,read('trace_ordered'))):
        assert int(r['call'])==i
        assert all(r[k]==o[k] for k in ('outer_groups','outer_bytes','active_groups','valid_lanes'))
        assert int(r['active_groups'])<=int(r['tested_groups'])<=int(r['outer_groups'])
    k,a,n,p,s,c,r=np.array([[int(w[x]) for x in ('outer_groups','active_groups','tested_groups','valid_lanes','scanned_groups','view_bytes','rebuilt_groups')] for w in raw]).mean(axis=0)
    ex=r if v in ['simd','wide','scratch'] else 0
    live.append([v,len(raw),sum(int(w['rebuilt_groups'])>0 for w in raw) if v!='ordered' else '',k,a,p,n,k-n,
                 100*(k-n)/k,100*(k-n)/(k-a),400*(k-n)/(4*k-p),ex,100*(k-n-ex)/k,s,c/2**20])
save('live','variant calls outer_rebuilds outer active valid_lanes tested skipped skipped_pct empty_removed_pct invalid_lanes_removed_pct added_3d net_saved_vs_force_pct scanned view_capacity_MiB',live)
if len(sys.argv)>2:sys.exit()
timing('confirm',['ordered','scratch','plain'],'longer',2500)
slopes=[]
for v in ('ordered','simd','scratch'):
    folder=base if v=='ordered' else d
    stem='ns_'+v+'_101'
    meta=json.loads((folder/(stem+'.json')).read_text())
    assert (meta['variant'],meta['steps'],meta['threads'],meta['interval'],meta['seed'],meta['deterministic'])==(v,500000,4,250,101,True)
    assert meta['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
    seq=read(stem,folder)
    assert len(seq)==len(ref) and [int(r['step']) for r in seq]==list(range(0,500001,250))
    mismatches=[sum(r[k]!=q[k] for r,q in zip(seq,ref)) for k in ('x_sha256','v_sha256','f_sha256','ek_sha256')]
    assert seq==ref and all(len(r['x_sha256'])==64 for r in seq),(v,mismatches)
    t,e=np.array([[float(r[k]) for r in seq] for k in ('ps','total')])
    for start,end in [(0,1000),(0,500),(500,1000)]+[(i,i+100) for i in range(0,1000,100)]:
        ix=(t>=start)&(t<=end)
        x=t[ix]; y=e[ix]
        b,c=np.polyfit(x,y,1)
        slopes.append([v,start,end,len(x),b,np.sqrt(np.mean((y-(c+b*x))**2)),np.ptp(y),y[-1]-y[0],*mismatches])
save('stability','variant start_ps end_ps samples slope_kJ_mol_ps detrended_rms_kJ_mol peak_to_peak_kJ_mol delta_kJ_mol full_x_mismatch full_v_mismatch full_f_mismatch full_ek_mismatch',slopes)
