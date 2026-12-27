from pathlib import Path
from collections import defaultdict
import csv,numpy as np,json
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def write(name,header,records):
    with open(name+'.csv','w') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(records)
paired=[]
for p in ['screen','combine','confirm','follow']:
    if not Path(p+'.csv').exists(): continue
    raw=read(p+'.csv')
    for v in sorted(set(row['variant'] for row in raw)):
        def get(v,k):
            rows=sorted((r for r in raw if r['variant']==v),key=lambda r:int(r['round']))
            assert [int(r['round']) for r in rows]==list(range(len(rows)))
            return np.array([float(r[k]) for r in rows])
        for k in ['wall_s','loop_s','init_s','rss_MiB']:
            base=get('stock',k); vals=get(v,k)
            if len(base)!=len(vals):continue
            savings=100*(1-vals/base)
            paired.append([p,v,k,len(base),np.median(base),np.median(vals),*np.percentile(savings,[25,50,75]),(vals<base).sum(),np.median(base/vals)])
write('paired','stage variant metric n stock_med test_med q25_pct savings_pct q75_pct wins speedup',paired)
records=[]
for p in sorted(Path('.').glob('ns_*_*.json')):
    meta=json.loads(p.read_text())
    if meta['steps']!=500000:continue
    a=read(p.with_suffix('.csv'))
    assert len(a)==2001
    t,k,e,f=(np.array([float(r[key]) for r in a]) for key in ['ps','kinetic','total','max_force'])
    assert np.isfinite([t,k,e,f]).all()
    for i,j in [(0,1000),(0,500),(500,1000)]+[(i,i+100) for i in range(0,1000,100)]:
        sl=slice(i*2,j*2+1)
        x=t[sl]/1000
        y=e[sl]
        line=np.polyfit(x,y,1)
        records.append([meta['variant'],meta['seed'],i,j,len(x),line[0],np.std(y-np.polyval(line,x)),y[-1]-y[0],np.ptp(y),np.mean(k[sl][:20]),np.mean(k[sl][-20:]),max(f[sl])])
write('drift','variant seed start_ps end_ps samples slope_kJ_mol_ns residual_RMS_kJ_mol delta_kJ_mol span_kJ_mol first10ps_K_kJ_mol last10ps_K_kJ_mol peak_F_kJ_mol_nm',records)
if Path('audit.csv').exists():
    a=read('audit.csv')
    write('accuracy','variant frames ref_l2 ref_max ref_dE stock_l2 stock_max stock_dE',
          [[v,len(rows),*[max(abs(float(r[k])) for r in rows) for k in list(a[0])[2:]]] for v in sorted(set(r['variant'] for r in a)) if (rows:=[r for r in a if r['variant']==v])])
