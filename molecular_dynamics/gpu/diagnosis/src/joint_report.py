"""Independent CPU reduction of V8 device measurements and long traces."""
import hashlib
import json
from pathlib import Path

import numpy as np

from bench_joint import BASE, NAMES, LABEL, select
from fit_joint import evaluate
from split_report import V2, pair_test, read, report

V6=V2.parent/'v6'
STAGES=('pilot','balanced','holdout','confirm')


def timing(source,out):
    chosen=select(read(source/'balanced.csv'))[0]
    pairs,summary=[],[]
    rng=np.random.default_rng(89351)
    for stage in STAGES:
        records=read(source/(stage+'.csv'))
        pilot=stage=='pilot'
        n=2 if pilot else 10
        names=[BASE,chosen] if stage=='confirm' else NAMES
        t={(int(r['round']),r['variant']):r for r in records if int(r['round'])>=0}
        assert len(t)==n*len(names)
        for i in range(n):
            assert sorted(int(t[i,v]['order']) for v in names)==list(range(len(names)))
            assert len({t[i,v].get('seed',101) for v in names})==1
            if not pilot:
                assert int(t[i,BASE]['seed'])==(dict(balanced=47,holdout=57,confirm=67)[stage]+i)*101
        for v in names[1:]:
            if not pilot:
                assert sorted(int(t[i,v]['order']) for i in range(n))==sorted(list(range(len(names)))*(n//len(names)))
            for metric in ('wall_s','loop_s'):
                a,b=[np.array([float(t[i,k][metric]) for i in range(n)]) for k in (BASE,v)]
                assert np.isfinite(a+b).all() and min(a)>0 and min(b)>0
                diff=100*(b/a-1)
                key=[stage,LABEL[v],metric]
                for i in range(n):
                    pairs.append([*key,i,t[i,v].get('seed',101),a[i],b[i],diff[i]])
                interval=['','']
                if not pilot:
                    draws=rng.choice(diff,size=(20000,n))
                    interval=np.percentile(np.median(draws,axis=1),[2.5,97.5])
                summary.append([*key,n,np.median(a),np.median(b),np.median(diff),sum(diff<0),min(diff),max(diff),*interval])
    report(out/'pairs.csv','stage mode metric round seed V2_s test_s change_pct',pairs)
    report(out/'timing.csv','stage mode metric n V2_s test_s median_change_pct wins min_pct max_pct boot_low boot_high',summary)


def frames(source,out,variants=NAMES,labels=LABEL,controls=None):
    rows=[]
    with np.load(source/'frames.npz') as data, np.load(V6/'frames.npz') as archive:
        def force(name):
            key='force_'+data['key_'+name].item()
            f=data[key] if key in data else archive[key]
            assert hashlib.sha256(f.tobytes()).hexdigest()==key[6:]
            assert np.isfinite(f).all() and f.shape==(21,8867,3)
            return f
        for ref in controls or ['reference',BASE,'stock']:
            f0=force(ref)
            norm=lambda x: np.sqrt((x*x).sum(axis=(1,2)))
            for v in [*variants,'repeat']:
                df=force(v)-f0
                de=data['energy_'+v]-data['energy_'+ref]
                assert np.isfinite(de).all()
                rel=norm(df)/norm(f0)
                for i in range(21):
                    rows.append([labels.get(ref,ref),labels.get(v,v),50*i,rel[i],abs(df[i]).max(),
                                 de[i],np.count_nonzero(df[i])])
    report(out/'forces.csv','control mode ps rel_l2 max_abs_force_kJ_mol_nm delta_E_kJ_mol components_changed',rows)


def broad(source,out,variants=NAMES,labels=LABEL):
    # Direct energy is negative. F_x of the left charge equals dE/dr.
    # Use Simpson integration on the even number of intervals ending at 0.9990234375 nm.
    rows=[]
    for name in variants:
        data=read(source/('broad_'+name+'.csv'))
        assert len(data)==3840
        assert all(float(r['net_kJ_mol_nm'])==0. for r in data)
        def trace(direction):
            return np.array([[float(r[k]) for r in data if r['sweep']==direction]
                             for k in ('r_nm','energy_kJ_mol','force_kJ_mol_nm')])
        x,u,f=trace('forward')
        xb,ub,fb=trace('reverse')[:,::-1]
        assert np.array_equal(x,np.arange(128,2048)*2.**-11) and np.array_equal(x,xb)
        assert np.isfinite(u+ub+f+fb).all()
        h=2.**-11
        integ=h/3*(f[0]+f[-2]+4*sum(f[1:-2:2])+2*sum(f[2:-2:2]))
        for d in [1,2,4,8]:
            mid=np.arange(2*d,len(x)-2*d)
            deriv=(u[mid-2*d]-8*u[mid-d]+8*u[mid+d]-u[mid+2*d])/(12*d*h)
            for lo,hi in [(0.0625,1.),(0.0625,.25),(.25,.5),(.5,.75),(.75,1.)]:
                ix=(x[mid]>=lo)&(x[mid]<hi)
                err=deriv[ix]-f[mid[ix]]
                rows.append([labels[name],lo,hi,d*h,sum(ix),np.linalg.norm(err)/np.linalg.norm(f[mid[ix]]),
                             max(abs(err)),max(abs(f-fb)),max(abs(u-ub)),integ,u[-2]-u[0],integ-(u[-2]-u[0])])
    report(out/'broad.csv','mode lo_nm hi_nm h_nm n rel_l2 max_abs reverse_F reverse_E full_work full_dE full_residual',rows)


def drift(source,out):
    rows,means=[],[]
    variants=[BASE,*select(read(source/'balanced.csv'))]
    windows=[(0,1000),(0,100),(0,500),(500,1000)]
    for seed in (101,202):
        with np.load(V2/f'initial_{seed}.npz') as init:
            start=hashlib.sha256(init['x'].tobytes()+init['v'].tobytes()).hexdigest()
        for v in variants:
            path=V2/f'ns_stability_{seed}_{v}.csv' if v==BASE else source/f'stability_{seed}_{v}.csv'
            raw=read(path)
            assert len(raw)==len({r['xv_sha256'] for r in raw})==2001
            assert raw[0]['xv_sha256']==start
            t,e,g=np.array([[float(r[k]) for r in raw] for k in ('ps','total_kJ_mol','max_constraint_nm')])
            assert np.array_equal(t,np.arange(2001)*.5) and np.isfinite(e+g).all() and min(g)>=0
            for lo,hi in windows:
                ix=(t>=lo)&(t<=hi)
                x,y=t[ix]/1000,e[ix]
                line=np.polyfit(x,y,1)
                rows.append([LABEL[v],seed,lo,hi,len(x),line[0],np.std(y-np.polyval(line,x)),max(g[ix]),y[-1]-y[0]])
    for lo,hi in windows:
        for v in variants:
            a,b=[r[5] for r in rows if r[0]==LABEL[v] and r[2:4]==[lo,hi]]
            mean=(a+b)/2
            if v==BASE:
                ref=mean
            means.append([LABEL[v],lo,hi,a,b,mean,mean-ref,100*(mean/ref-1)])
    report(out/'drift.csv','mode seed start_ps end_ps n slope_kJ_mol_ns rms_kJ_mol max_constraint_nm net_kJ_mol',rows)
    report(out/'drift_means.csv','mode start_ps end_ps slope_101 slope_202 mean_kJ_mol_ns delta_vs_v2 change_pct',means)


def alternating(source,out):
    candidate=select(read(source/'balanced.csv'))[0]
    raw=read(source/'interleave.csv')
    assert len(raw)==130
    data=[]
    for v in [BASE,candidate]:
        path=V2/f'ns_stability_101_{v}.csv' if v==BASE else source/f'stability_101_{v}.csv'
        long=read(path)
        short=[r for r in raw if r['variant']==v]
        assert [int(r['block']) for r in short]==list(range(-1,64))
        for i,r in enumerate(short,1):
            assert int(r['step'])==250*i and r['xv_sha256']==long[i]['xv_sha256']
        data.append(short[1:])
    a,b=data
    assert sum(int(r['order']) for r in a)==32
    assert all(int(x['order'])+int(y['order'])==1 for x,y in zip(a,b))
    rows=[]
    for order in ('both','0','1'):
        times=np.array([[float(r['loop_s']) for r in pair] for pair in zip(a,b)
                        if order=='both' or pair[1]['order']==order])
        changes=100*(times[:,1]/times[:,0]-1)
        rows.append([LABEL[candidate],order,len(changes),sum(changes<0),*times.sum(axis=0),
                     *np.percentile(changes,[25,50,75])])
    report(out/'alternating.csv','mode candidate_order n wins V2_s test_s p25_change_pct median_change_pct p75_change_pct',rows)


def summarize(source,out):
    evaluate(json.loads((source/'joint.json').read_text()),out/'analytic.csv')
    timing(source,out)
    frames(source,out)
    pair_test(source,out,['pair_'+v for v in NAMES])
    broad(source,out)
    drift(source,out)
    alternating(source,out)
