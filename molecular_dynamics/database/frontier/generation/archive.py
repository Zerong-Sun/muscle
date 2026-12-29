"""Archive frozen runs, then score them. No target-dependent choice is made here."""
import csv,gzip,json,re,sys,tempfile
from pathlib import Path
import numpy as np
import campaign,budget,hybrid
from metrics import evaluate,CA,STOCK,PRIMARY

PLANS=dict(formal=campaign,budget=budget,hybrid=hybrid)
COSTS=['imports_s','init_s','generation_s','selection_s','prepare_s','md_s','audit_s','write_s']
METRICS=(*PRIMARY,'native_max','near_new_max','rmsf_max_nm','rg_w1_nm','weight_effective_frames')
def trials():
    for phase,mod in PLANS.items():
        for seed,order in zip(mod.SEEDS,mod.ORDERS):
            for arm in order:
                yield phase,seed,arm,f'{arm}_{seed}'

def table(path,rows):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'wt',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def baseline():
    walls=[]
    for seed in (101,202):
        m=json.loads((STOCK/f'ns_stock_{seed}.json').read_text())
        assert m['steps']==500000 and m['props']['DeviceName']=='Apple M2 Pro'
        log=(STOCK/f'ns_stock_{seed}.log').read_text()
        walls.append(float(re.search(r'([\d.]+) real ',log).group(1)))
    return min(walls),max(walls)

def pack(root,out,partial):
    arrays={}
    states=[]
    preps=[]
    records={}
    for phase,seed,arm,name in trials():
        p=root/phase/name
        if partial and not p.with_suffix('.cost').exists():
            continue
        assert (p/'output.npz').is_file(),p
        meta=json.loads((p/'meta.json').read_text())
        meta['wall_s']=float(p.with_suffix('.cost').read_text())
        assert meta['seed']==seed and meta['arm']==arm and meta['props']['DeviceName']=='Apple M2 Pro'
        assert meta['props']['Precision']=='single' and meta['props']['UseCpuPme']=='false'
        assert meta['wall_s']>=meta['process_inner_s']>=sum(meta[k] for k in COSTS)
        with np.load(p/'output.npz') as v:
            assert np.array_equal(v['ca'],CA)
            arrays[name+'_x0']=v['x0'][CA]
            for field in ('raw','placed','xyz'):
                arrays[name+'_'+field]=v[field][:,CA,:]
            for field in ('start_weights','weights'):
                arrays[name+'_'+field]=v[field]
        rs=read(p/'states.csv')
        ps=read(p/'prepare.csv')
        assert len(rs)==len(arrays[name+'_xyz']) and len(ps)==meta['k']
        assert all(int(r['step'])<=meta['steps_per_start'] for r in rs)
        for i in range(meta['k']):
            assert max(int(r['step']) for r in rs if int(r['i'])==i)==meta['steps_per_start']
        assert abs(sum(float(r['elapsed_s']) for r in rs)-meta['md_s'])<1.e-8
        assert abs(sum(float(r['prep_s']) for r in ps)-meta['prepare_s'])<1.e-8
        assert all(float(r['max_constraint_nm'])<1.e-4 for r in rs)
        assert np.allclose([float(r['weight']) for r in ps],arrays[name+'_start_weights'])
        states.extend(dict(run=name,**r) for r in rs)
        preps.extend(dict(run=name,**r) for r in ps)
        records[name]=meta
    np.savez_compressed(out/'conformations.npz',**arrays)
    table(out/'states.csv',states)
    table(out/'prepare.csv',preps)
    (out/'measurements.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n')

def analyze(out,dest,partial=False):
    records=json.loads((out/'measurements.json').read_text())
    with np.load(out/'conformations.npz') as z:
        arrays=dict(z)
    with np.load(STOCK/'ns_stock_101.frames.npz') as z:
        base=z['x'][0]
    fast,slow=baseline()
    rows=[]
    metrics=[]
    pairs=[]
    residues=[]
    with tempfile.TemporaryDirectory() as tmp:
        t=Path(tmp)
        for phase,seed,arm,name in trials():
            if partial and name not in records:
                continue
            m=records[name]
            x0=base.copy()
            x0[CA]=arrays[name+'_x0']
            if arm not in ('loop','loop40'):
                assert np.array_equal(base[CA],x0[CA])
            for stage in ('raw','placed','xyz'):
                pred=arrays[name+'_'+stage]
                w=arrays[name+('_weights' if stage=='xyz' else '_start_weights')]
                assert np.isclose(w.sum(),1.) and (w>0).all()
                info=evaluate(x0,pred,w,t)
                metrics.append(dict(run=name,stage=stage,**info))
            pairs.extend(dict(run=name,**r) for r in read(t/'metrics_pairs.csv'))
            residues.extend(dict(run=name,**r) for r in read(t/'metrics_residues.csv'))
            row={key:m[key] for key in ['arm','seed','n','k','steps','total_ps',*COSTS,'wall_s']}
            row['other_s']=row['wall_s']-sum(row[k] for k in COSTS)
            rows.append(dict(phase=phase,**row,step_ratio=500000/m['steps'],
                     fast_ratio=fast/m['wall_s'],slow_ratio=slow/m['wall_s'],
                     **{key:info[key] for key in METRICS},pass_all=info['pass_all'],
                     pass_100=int(info['pass_all'] and 100*m['wall_s']<=fast)))
    table(dest/'trials.csv',rows)
    table(dest/'scores.csv',metrics)
    table(dest/'pairs.csv.gz',pairs)
    table(dest/'residues.csv.gz',residues)
    summary=[]
    for arm in dict.fromkeys(r['arm'] for r in rows):
        sub=[r for r in rows if r['arm']==arm]
        med=lambda k:float(np.median([r[k] for r in sub]))
        avg=lambda k:float(np.mean([r[k] for r in sub]))
        summary.append(dict(arm=arm,runs=len(sub),steps=sub[0]['steps'],step_ratio=sub[0]['step_ratio'],
            wall_median_s=med('wall_s'),wall_mean_s=avg('wall_s'),
            **{k:avg(k) for k in COSTS+['other_s']},
            fast_ratio=med('fast_ratio'),slow_ratio=med('slow_ratio'),
            **{k:avg(k) for k in METRICS},passed=sum(r['pass_all'] for r in sub),
            within_budget=sum(r['fast_ratio']>=100 for r in sub),pass_100=sum(r['pass_100'] for r in sub)))
    table(dest/'summary.csv',summary)
    matches=[]
    for seed in hybrid.SEEDS:
        for a,b in [('loop','stock'),('loop40','stock40')]:
            ai,bi=f'{a}_{seed}',f'{b}_{seed}'
            if ai not in records or bi not in records:
                continue
            ma,mb=records[ai],records[bi]
            matches.append(dict(seed=seed,loop=a,stock=b,wall_gain=mb['wall_s']/ma['wall_s'],
                md_gain=mb['md_s']/ma['md_s'],same_ids=int(ma['proposal']['selected_ids']==mb['proposal']['selected_ids']),
                same_weights=int(np.array_equal(arrays[ai+'_weights'],arrays[bi+'_weights'])),
                max_initial_nm=abs(arrays[ai+'_x0']-arrays[bi+'_x0']).max(),
                max_selected_nm=abs(arrays[ai+'_raw']-arrays[bi+'_raw']).max()))
    if matches:
        table(dest/'matched.csv',matches)

def verify(out):
    records=json.loads((out/'measurements.json').read_text())
    states=read(out/'states.csv')
    preps=read(out/'prepare.csv')
    assert len(records)==sum(1 for _ in trials())
    assert len(states)==sum((20 if m['k']==1 else 5*m['k']) for m in records.values())
    assert len(preps)==sum(m['k'] for m in records.values())
    for name,m in records.items():
        rs=[r for r in states if r['run']==name]
        ps=[r for r in preps if r['run']==name]
        assert m['wall_s']>=m['process_inner_s']>=sum(m[k] for k in COSTS)
        assert np.isclose(sum(float(r['elapsed_s']) for r in rs),m['md_s'])
        assert np.isclose(sum(float(r['prep_s']) for r in ps),m['prepare_s'])
        assert np.isclose(sum(float(r['weight']) for r in ps),1)
        assert [int(r['id']) for r in ps]==m['proposal']['selected_ids']
        assert all(0<float(r['max_constraint_nm'])<1.e-4 and np.isfinite(float(r['temperature_K'])) for r in rs)
    with tempfile.TemporaryDirectory() as folder:
        dest=Path(folder)
        analyze(out,dest)
        for key in ('trials','scores','summary','matched'):
            a=read(out/(key+'.csv'))
            b=read(dest/(key+'.csv'))
            assert len(a)==len(b)
            for x,y in zip(a,b):
                assert x.keys()==y.keys()
                for k in x:
                    if x[k]!=y[k]:
                        assert np.isclose(float(x[k]),float(y[k]),rtol=1.e-9,atol=1.e-12),k
    print('Verified trial inputs, stage scores, full costs, summaries and paired timing ratios')

if __name__=='__main__':
    if sys.argv[1]=='--verify':
        verify(Path(sys.argv[2]))
    else:
        root,out=map(Path,sys.argv[1:3])
        partial='--partial' in sys.argv
        out.mkdir(exist_ok=partial)
        pack(root,out,partial)
        analyze(out,out,partial)
