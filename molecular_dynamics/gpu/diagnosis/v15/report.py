"""Recompute the tables from raw V15 runs. NumPy only, no GPU or OpenMM."""
import random
import numpy as np
from tasks import SEEDS, MODES, control, verify
from panels15 import STAGES, PROBES, FINAL, CANDIDATE
import stats14
from stats14 import read, write, accuracy, QUALITY

def timings(src,out,stages=STAGES):
    rows=[]
    pairs=[]
    for stage in stages:
        arms,n,steps,seed=STAGES[stage]
        records=read(src/(stage+'.csv'))
        start=0 if stage=='pilot' else -1
        assert len(records)==len(arms)*(n-start)
        rng=random.Random(seed)
        samples=[]
        for i in range(start,n):
            order=arms if i<0 else (rng.sample(arms,len(arms)) if i%2==0 else order[::-1])
            batch=records[(i-start)*len(arms):(i-start+1)*len(arms)]
            for j,r in enumerate(batch):
                assert int(r['round'])==i and int(r['order'])==j and order[j]==r['arm']
                assert int(r['steps'])==(250 if i<0 else steps) and int(r['seed'])==seed+101*i
                assert 0<float(r['loop_s'])<float(r['wall_s'])
            if i>=0:
                samples.append({r['arm']:r for r in batch})
        idx=np.random.default_rng(15000+n).integers(0,n,size=(20000,n))
        comparisons=[('V14',a) for a in arms[1:]]
        if stage in ('third','confirm','sustained'):
            comparisons.append(('base256',CANDIDATE))
        for ref,arm in comparisons:
            for metric in ['wall_s','loop_s']:
                x,y=[np.array([float(g[k][metric]) for g in samples]) for k in (ref,arm)]
                delta=100*(y/x-1)
                low,high=np.percentile(np.median(delta[idx],axis=1),[2.5,97.5])
                rows.append([stage,ref,arm,metric,n,np.median(x),np.median(y),np.median(delta),
                             low,high,sum(y<x),min(y),max(y)])
                for g,a,b,d in zip(samples,x,y,delta):
                    pairs.append([stage,ref,arm,metric,g[arm]['seed'],int(g[arm]['order'])<int(g[ref]['order']),a,b,d])
    write(out/'times.csv','stage ref arm metric n ref_s median_s paired_pct low95 high95 wins min_s max_s',rows)
    write(out/'pairs.csv','stage ref arm metric seed candidate_first ref_s time_s pct',pairs)

def traces(src,out,folders=('.','repeat')):
    tables=[]
    for folder in folders:
        ks=read(src/folder/'kernel.csv')
        arrays=read(src/folder/'arrays.csv')
        for arm in sorted(set(r['variant'] for r in ks)):
            k={r['kernel']:r for r in ks if r['variant']==arm}
            pre=k.get('prepareSpline')
            keys=['gridSpreadCharge','gridInterpolateForce']
            if pre:
                keys.append('prepareSpline')
            assert all(int(k[name]['count'])==1004 for name in keys)
            med=[float(k[name]['median_us']) for name in keys]
            deposits=sum(float(k[name]['us_step']) for name in keys)
            pme=sum(float(r['us_step']) for r in k.values() if r['module'].startswith('PME_') or r['kernel']=='prepareSpline')
            buf=sum(int(r['sum_bytes']) for r in arrays if r['variant']==arm and r['name']=='sharedSplines' and r['action']=='alloc')
            assert buf==16*8867*dict(V14=0,cell=1,cell128=1,full=8,lanes=10,one=8,prep=8,preflat=8,prep25=8,
                                     plain=1,plain128=1,base128=1,base256=1,tile=1).get(arm,4)
            tables.append([folder,arm,buf,*med[:2],med[2] if pre else 0,sum(med),deposits,pme])
    write(out/'profile.csv','batch arm reserved_B spread_median_us gather_median_us prepare_median_us sum_medians_us combined_us_step PME_us_step',tables)

def gates(src,out):
    rows=[]
    ref=read(control(101,src))[:11]
    for arm in MODES:
        verify(src/f'test_{arm}.log',arm)
        run=read(src/f'test_{arm}_{arm}_101.csv')
        assert len(run)==11 and all(a['ps']==b['ps'] and a['xv_sha256']==b['xv_sha256'] for a,b in zip(run,ref))
        rows.append([arm,MODES[arm],len(run),max(abs(float(a['total_kJ_mol'])-float(b['total_kJ_mol'])) for a,b in zip(run,ref))])
    write(out/'gates.csv','arm mode same_states max_delta_E',rows)

def held(src,out):
    with np.load(src/'held.npz') as x:
        assert np.array_equal(x['seeds'],SEEDS) and np.array_equal(x['steps'],[250,1250])
        assert x['x'].shape==(20,8867,3) and np.isfinite(x['x']).all()
    rows=[]
    with np.load(src/'truth.npz') as truth,np.load(src/'eval_V14.npz') as reference:
        ref,base=dict(truth),dict(reference)
        for arm in PROBES:
            for mode in ('evaluate','paths'):
                verify(src/f'{mode}_{arm}.log',arm)
            with np.load(src/f'eval_{arm}.npz') as frames:
                data=dict(frames)
                for label,f,e in [('total','F','E'),('reciprocal','R','U')]:
                    for j,seed in enumerate([*SEEDS,'all']):
                        i=slice(2*j,2*j+2) if seed!='all' else slice(None)
                        m=accuracy(data[f][i],data[e][i],ref[f][i],ref[e][i])
                        df=abs(data[f][i]-base[f][i]).max()
                        du=abs(data[e][i]-base[e][i]).max()
                        assert df==0 and (e=='E' or du==0)
                        rows.append([arm,label,seed,*m,df,du])
            assert (src/f'paths_{arm}.csv').read_bytes()==(src/'paths_V14.csv').read_bytes()
    write(out/'held.csv','arm group seed '+QUALITY+' max_F_vs_V14 max_U_vs_V14',rows)
    # Same finite-difference and quadrature convention as V14.
    stats14.SEEDS=SEEDS
    stats14.FINAL=PROBES
    stats14.paths(src,out)

def readback(src,out):
    x,y=[np.array([np.loadtxt(src/f'readback/{arm}_{i}.csv',delimiter=',',skiprows=1)
                   for i in range(8)]) for arm in FINAL[:2]]
    for a in [x,y]:
        assert a.shape==(8,20,5) and np.all(a[:,:,0]==np.arange(20)) and np.isfinite(a).all()
    assert np.all(x[:,:,2]==x[0,:,2]) and np.array_equal(x[:,:,2],y[:,:,2])
    rows=[]
    for j,label in enumerate(['total','reciprocal','direct','rest'],1):
        for name,d in [('V14_repeat',x[::2]-x[1::2]),('cubic256_repeat',y[::2]-y[1::2]),('cubic256_minus_V14',y-x)]:
            u=d[:,:,j]
            rows.append([label,name,u.size,u.mean(),np.sqrt(np.mean(u*u)),abs(u).max()])
    write(out/'readback.csv','term comparison n mean rms max_abs',rows)

def drift(src,out):
    rows=[]
    for seed in SEEDS:
        for arm in FINAL[:2]:
            path=control(seed,src) if arm=='V14' else src/f'ns_{seed}_{arm}_{arm}_{seed}.csv'
            if path.parent==src:
                verify(src/f'ns_{seed}_{arm}.log',arm)
            raw=read(path)
            t,e,c=[np.array([float(r[k]) for r in raw]) for k in ('ps','total_kJ_mol','max_constraint_nm')]
            assert np.array_equal(t,np.arange(2001)/2) and np.isfinite(e+c).all()
            h=[r['xv_sha256'] for r in raw]
            if arm=='V14':
                hashes=h
                baseline=e
            same=sum(a==b for a,b in zip(h,hashes))
            assert h==hashes,(arm,seed,same)
            for start in (0,100,500):
                j=t>=start
                tt=t[j]*.001
                slope,b=np.polyfit(tt,e[j],1)
                rows.append([arm,seed,start,slope,abs(slope),np.std(e[j]-slope*tt-b),c[j].max(),
                             same,abs(e[j]-baseline[j]).max()])
    write(out/'drift.csv','arm seed start_ps slope abs_slope detrended_rms max_constraint_nm same_states_full peak_delta_E',rows)
    summary=[]
    idx=np.random.default_rng(15211).integers(len(SEEDS),size=(50000,len(SEEDS)))
    for start in (0,100,500):
        for arm in FINAL[:2]:
            v=np.array([r[3:] for r in rows if r[0]==arm and r[2]==start])
            if arm=='V14':
                ref=v
            d=v[:,1]-ref[:,1]
            lo,hi=np.percentile(d[idx].mean(axis=1),[2.5,97.5])
            summary.append([arm,start,len(v),*v[:,:3].mean(axis=0),v[:,3].max(),int(v[:,4].sum()),
                            d.mean(),lo,hi,sum(d<0),v[:,5].max()])
    write(out/'means.csv','arm start_ps n signed mean_abs rms max_constraint_nm same_states_full delta low95 high95 wins peak_delta_E',summary)

def summarize(src,out):
    for fn in [gates,timings,traces,held,readback,drift]:
        fn(src,out)
