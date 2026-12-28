"""V9 paired GPU timings, force checks and drift by seed. Positive deltas mean increases."""
from itertools import permutations
import hashlib
from pathlib import Path

import numpy as np

from bench_fp import BASE, V8, V9, LABEL, NAMES, BATCHES
from long_fp import SEEDS
from joint_report import frames, broad, pair_test, read, report, V2
from fp_verify import report_holdout

OLD=V2.parent/'v8'
COMPARISONS=((BASE,V8),(BASE,V9),(V8,V9))


def timing(source,out, names=NAMES, batches=BATCHES, comparisons=COMPARISONS, labels=LABEL, planned=None):
    pairs,summary=[],[]
    rng=np.random.default_rng(92311)
    for stage,(offset,steps) in batches.items():
        raw=read(source/(stage+'.csv'))
        assert len(raw)==13*len(names)
        t={(int(r['round']),r['variant']):r for r in raw}
        for i in range(-1,12):
            assert sorted(int(t[i,v]['order']) for v in names)==list(range(len(names)))
            assert all(int(t[i,v]['steps'])==(steps if i>=0 else 250) and
                       int(t[i,v]['seed'])==(offset+max(0,i))*101 for v in names)
        orders=[tuple(sorted(names,key=lambda v:int(t[i,v]['order']))) for i in range(12)]
        expected=list(permutations(names))*2 if planned is None else planned(stage)
        assert sorted(orders)==sorted(expected)
        for a,b in comparisons:
            for metric in ('wall_s','loop_s'):
                x,y=[np.array([float(t[i,v][metric]) for i in range(12)]) for v in (a,b)]
                assert np.isfinite(x+y).all() and min(x)>0 and min(y)>0
                change=100*(y/x-1)
                key=[stage,labels[a],labels[b],metric]
                for i in range(12):
                    pairs.append([*key,i,t[i,b]['seed'],x[i],y[i],change[i]])
                samples=rng.choice(change,size=(20000,12))
                interval=np.percentile(np.median(samples,axis=1),[2.5,97.5])
                summary.append([*key,len(x),np.median(x),np.median(y),np.median(change),
                                sum(change<0),min(change),max(change),*interval])
    report(out/'pairs.csv','stage control test metric round seed control_s test_s change_pct',pairs)
    report(out/'timing.csv','stage control test metric n control_s test_s median_change_pct wins min_pct max_pct boot_low boot_high',summary)


def trace(source,seed,v):
    if seed in (101,202):
        if v==BASE:
            return V2/f'ns_stability_{seed}_{BASE}.csv'
        if v==V8:
            return OLD/f'stability_{seed}_{V8}.csv'
    return source/f'stability_{seed}_{v}.csv'


def drift(source,out):
    rows,means,differences=[],[],[]
    windows=[(0,1000),(0,100),(0,500),(500,1000)]
    slopes={}
    for seed in SEEDS:
        with np.load((V2 if seed in (101,202) else source)/f'initial_{seed}.npz') as init:
            start=hashlib.sha256(init['x'].tobytes()+init['v'].tobytes()).hexdigest()
        for v in NAMES:
            data=read(trace(source,seed,v))
            assert len(data)==len({r['xv_sha256'] for r in data})==2001
            assert data[0]['xv_sha256']==start
            t,e,g=np.array([[float(r[k]) for r in data] for k in ('ps','total_kJ_mol','max_constraint_nm')])
            assert np.array_equal(t,np.arange(2001)*.5) and np.isfinite(e+g).all() and min(g)>=0
            for lo,hi in windows:
                ix=(t>=lo)&(t<=hi)
                x,y=t[ix]/1000,e[ix]
                line=np.polyfit(x,y,1)
                slopes[seed,v,lo,hi]=line[0]
                rows.append([LABEL[v],seed,lo,hi,len(x),line[0],np.std(y-np.polyval(line,x)),max(g[ix]),y[-1]-y[0]])
    for lo,hi in windows:
        for group,seeds in [('all',SEEDS),('fresh',SEEDS[2:]),('original',SEEDS[:2])]:
            values={v:np.array([slopes[s,v,lo,hi] for s in seeds]) for v in NAMES}
            for v,x in values.items():
                means.append([group,LABEL[v],lo,hi,len(x),x.mean(),np.median(x),np.std(x,ddof=1)])
            for a,b in COMPARISONS:
                # Exact empirical paired bootstrap. Resample seeds, never time points.
                n=len(seeds)
                delta=values[b]-values[a]
                draws=np.indices((n,)*n).reshape(n,-1)
                interval=np.percentile(np.mean(delta[draws],axis=0),[2.5,97.5])
                differences.append([group,LABEL[a],LABEL[b],lo,hi,n,delta.mean(),np.median(delta),
                                    100*delta.mean()/values[a].mean(),sum(delta<0),*interval])
    report(out/'drift.csv','mode seed start_ps end_ps n slope_kJ_mol_ns rms_kJ_mol max_constraint_nm net_kJ_mol',rows)
    report(out/'drift_means.csv','group mode start_ps end_ps seeds mean_kJ_mol_ns median_kJ_mol_ns sd_kJ_mol_ns',means)
    report(out/'drift_diff.csv','group control test start_ps end_ps seeds mean_delta median_delta change_pct lower_count boot_low boot_high',differences)


def alternating(source,out):
    rows=[]
    for ref in (BASE,V8):
        raw=read(source/('interleave_'+LABEL[ref]+'.csv'))
        assert len(raw)==130
        data=[]
        for v in (ref,V9):
            long=read(trace(source,101,v))
            short=[r for r in raw if r['variant']==v]
            assert [int(r['block']) for r in short]==list(range(-1,64))
            for i,r in enumerate(short,1):
                assert int(r['step'])==250*i and r['xv_sha256']==long[i]['xv_sha256']
            data.append(short[1:])
        a,b=data
        assert sum(int(r['order']) for r in a)==32
        assert all(int(x['order'])+int(y['order'])==1 for x,y in zip(a,b))
        for order in ('both','0','1'):
            times=np.array([[float(r['loop_s']) for r in pair] for pair in zip(a,b)
                            if order=='both' or pair[1]['order']==order])
            changes=100*(times[:,1]/times[:,0]-1)
            rows.append([LABEL[ref],order,len(changes),sum(changes<0),*times.sum(axis=0),
                         *np.percentile(changes,[25,50,75])])
    report(out/'alternating.csv','control test_order n wins control_s V9_s p25_change_pct median_change_pct p75_change_pct',rows)


def summarize(source,out):
    report_holdout(source,out)
    timing(source,out)
    frames(source,out,NAMES,LABEL,['reference',BASE,V8,'stock'])
    pair_test(source,out,['pair_'+v for v in NAMES])
    broad(source,out,NAMES,LABEL)
    drift(source,out)
    alternating(source,out)
