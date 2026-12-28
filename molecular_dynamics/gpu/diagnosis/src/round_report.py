"""Reproducible V7 analysis. Pair by seed, never by order or runtime."""
import hashlib
from pathlib import Path

import numpy as np

from bench_rounds import BASE, NAMES
from split_report import V2, read, report, pair_test

STAGES = ('pilot','balanced','holdout')
LABEL = dict(zip(NAMES, ('V2','wide','mark','far','group')))
V6 = V2.parent/'v6'


def timing(source, out):
    pairs, summary = [], []
    rng = np.random.default_rng(34966)
    for stage in STAGES:
        data = read(source/(stage+'.csv'))
        n = 2 if stage=='pilot' else 10
        records = {(int(r['round']),r['variant']):r for r in data if int(r['round'])>=0}
        assert len(records)==5*n
        for i in range(n):
            assert sorted(int(records[i,v]['order']) for v in NAMES)==list(range(5))
            assert len({records[i,v].get('seed',101) for v in NAMES})==1
        if n==10:
            for v in NAMES:
                assert sorted(int(records[i,v]['order']) for i in range(n))==sorted(list(range(5))*2)
        comparisons = [(BASE,v) for v in NAMES[1:]]+[(NAMES[1],v) for v in NAMES[2:]]+[(NAMES[2],v) for v in NAMES[3:]]
        for control, test in comparisons:
            for metric in ('wall_s','loop_s'):
                a,b = [np.array([float(records[i,v][metric]) for i in range(n)]) for v in (control,test)]
                assert np.isfinite(a+b).all() and np.min(a)>0 and np.min(b)>0
                change = 100*(b/a-1)
                key = [stage,LABEL[control],LABEL[test],metric]
                for i in range(n):
                    pairs.append([*key,i,records[i,test].get('seed',101),a[i],b[i],change[i]])
                interval = ['','']
                if n>=10:
                    draws = rng.choice(change, size=(20000,n))
                    interval = np.percentile(np.median(draws,axis=1),[2.5,97.5])
                summary.append([*key,n,np.median(a),np.median(b),np.median(change),sum(change<0),
                                min(change),max(change),*interval])
    report(out/'pairs.csv','stage control test metric round seed control_s test_s change_pct',pairs)
    report(out/'timing.csv','stage control test metric pairs control_s test_s median_change_pct wins min_pct max_pct boot_low boot_high',summary)


def coverage(source,out):
    data = read(source/'rounds.csv')
    rows = []
    for v in NAMES[3:]:
        for seed in ('101','202','both'):
            # The initial state is evaluated three times. Keep its first evaluation.
            group = [r for r in data if r['variant']==v and (seed=='both' or r['seed']==seed) and int(r['call']) not in (1,2)]
            assert len(group)==(254 if seed=='both' else 127)
            def total(k):
                return sum(int(r[k]) for r in group)
            assert not any(total(k) for k in ['wrong','unguarded','escaped'])
            assert all(int(r['far_busy'])<=int(r['true_far_busy'])<=int(r['busy']) for r in group)
            count = 32*total('tiles')
            rows.append([LABEL[v],seed,len(group),total('rebuild'),count,total('far'),total('busy'),
                         total('far_busy'),total('true_far_busy'),total('hits'),total('short_hits'),
                         total('mixed_far_hits'),100*total('far')/count,100*total('far_busy')/total('busy'),
                         100*total('true_far_busy')/total('busy'),100*total('short_hits')/total('hits')])
    report(out/'coverage.csv','mode seed calls builds rounds marked busy marked_busy true_far_busy hits short_hits mixed_far_hits marked_pct marked_busy_pct true_far_busy_pct short_hit_pct',rows)


def drift(source,out):
    rows, means = [], []
    for seed in (101,202):
        with np.load(V2/f'initial_{seed}.npz') as a:
            start = hashlib.sha256(a['x'].tobytes()+a['v'].tobytes()).hexdigest()
        old = read(V2/f'ns_stability_{seed}_{BASE}.csv')
        v6 = read(V6/f'stability_{seed}_{BASE}-far8.csv')
        for mode,data in [('V2',old),('V6',v6)]+[(LABEL[v],read(source/f'stability_{seed}_{v}.csv')) for v in NAMES[3:]]:
            assert len(data)==2001 and data[0]['xv_sha256']==start
            assert len({r['xv_sha256'] for r in data})==2001
            t,e,g = np.array([[float(r[k]) for r in data] for k in ('ps','total_kJ_mol','max_constraint_nm')])
            assert np.array_equal(t,np.arange(2001)*0.5) and np.isfinite(e+g).all() and min(g)>=0
            for lo,hi in [(0,1000),(0,100),(0,500),(500,1000)]:
                ix = (t>=lo)&(t<=hi)
                x,y = t[ix]/1000,e[ix]
                line = np.polyfit(x,y,1)
                matches = sum(r['xv_sha256']==a['xv_sha256'] for r,a in zip(data[lo*2:hi*2+1],v6[lo*2:hi*2+1]))
                rows.append([seed,mode,lo,hi,len(x),line[0],np.std(y-np.polyval(line,x)),max(g[ix]),y[-1]-y[0],matches])
    for lo,hi in [(0,1000),(0,100),(0,500),(500,1000)]:
        for mode in ('V2','V6','far','group'):
            values=[r[5] for r in rows if r[1:4]==[mode,lo,hi]]
            if mode=='V2':
                control=np.mean(values)
            means.append([mode,lo,hi,*values,np.mean(values),np.mean(values)-control,100*(np.mean(values)/control-1)])
    report(out/'drift.csv','seed mode start_ps end_ps n slope_kJ_mol_ns rms_kJ_mol max_constraint_nm net_kJ_mol matches_v6',rows)
    report(out/'drift_means.csv','mode start_ps end_ps slope_101 slope_202 mean_kJ_mol_ns delta_vs_v2 change_pct',means)


def sweeps(source,out):
    pair_test(source,out,['pair_'+v for v in NAMES])
    rows = []
    for v in NAMES:
        for stage in ('pair','history'):
            raw = read(source/(stage+'_'+v+'.csv'))
            order = [r for r in raw if r['sweep']=='forward']
            reverse = [r for r in raw if r['sweep']=='reverse'][::-1]
            assert len(order)==len(reverse)==(139 if stage=='pair' else 225)
            assert [r['r_nm'] for r in order]==[r['r_nm'] for r in reverse]
            assert all(float(r['net_kJ_mol_nm'])==0 for r in raw)
            x = np.array([float(r['r_nm']) for r in order])
            def values(data,col):
                return np.array([float(r[col]) for r in data])
            f,b = [values(r,'force_kJ_mol_nm') for r in (order,reverse)]
            e,g = [values(r,'energy_kJ_mol') for r in (order,reverse)]
            assert np.isfinite(f+b+e+g).all()
            loop = np.trapezoid(f-b,x) if stage=='history' else ''
            rows.append([LABEL[v],stage,len(x),np.count_nonzero(f-b),max(abs(f-b)),max(abs(e-g)),loop])
    report(out/'sweeps.csv','mode sweep positions different_force max_abs_dF max_abs_dE loop_kJ_mol',rows)


def history_trace(source,out):
    scan = read(source/'trace.csv')
    controls = [read(source/('history_'+name+'.csv')) for name in NAMES]
    assert len(scan)==450
    for i,t in enumerate(scan):
        # Independent production-plugin scan and diagnostic-plugin replay.
        assert all(t[k]==x for k,x in controls[-1][i].items())
        bit = int(t['far_bit'])
        assert bit in (0,1) and 0<=int(t['rotation'])<32
        expected = controls[bit][i]
        assert not bit or float(t['r_nm'])>=0.5
        assert t['force_kJ_mol_nm']==expected['force_kJ_mol_nm']
    rows = []
    for f,r in zip(scan[:225],reversed(scan)):
        assert f['r_nm']==r['r_nm']
        def delta(k):
            return float(f[k])-float(r[k])
        rows.append([f['r_nm'], f['far_bit'], r['far_bit'], f['force_kJ_mol_nm'],
                     r['force_kJ_mol_nm'], delta('force_kJ_mol_nm'), delta('energy_kJ_mol')])
    report(out/'history_diff.csv','r_nm forward_far reverse_far forward_F reverse_F delta_F_kJ_mol_nm delta_E_kJ_mol',rows)


def frames(source,out):
    rows = []
    with np.load(source/'frames.npz') as data, np.load(V6/'frames.npz') as archive:
        def force(name):
            key='force_'+data['key_'+name].item()
            f=data[key] if key in data else archive[key]
            assert hashlib.sha256(f.tobytes()).hexdigest()==key[6:]
            assert np.isfinite(f).all() and f.shape==(21,8867,3)
            return f
        for control in ['reference',BASE,NAMES[1]]:
            f0=force(control)
            e0=data['energy_'+control]
            for v in NAMES:
                f=force(v)
                de=data['energy_'+v]-e0
                assert np.isfinite(de).all()
                df=f-f0
                norm=lambda a: np.sqrt(np.sum(a*a,axis=(1,2)))
                rel=norm(df)/norm(f0)
                for i in range(21):
                    rows.append([LABEL.get(control,control),LABEL[v],50*i,rel[i],
                                 abs(df[i]).max(),de[i],np.count_nonzero(df[i])])
    report(out/'forces.csv','control mode ps rel_l2 max_abs_force_kJ_mol_nm delta_E_kJ_mol components_changed',rows)


def summarize(source,out):
    timing(source,out)
    coverage(source,out)
    sweeps(source,out)
    history_trace(source,out)
    frames(source,out)
    drift(source,out)
