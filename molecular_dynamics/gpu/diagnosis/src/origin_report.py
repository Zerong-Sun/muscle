"""Coordinate error and momentum removal diagnostics, from archived observations only."""
import numpy as np

from trace_origin import PILOT, ARMS
from refine_origin import EXTRA
from walk_origin import N
from long_origin import SEEDS, ALL, NEW, FAST, CHOSEN
from energy_report import V2, STATS, fit, read, report, digest

OLD = V2.parent/'v10'
MODES = ('control',*ARMS,*EXTRA)


def start(root,s):
    return digest(OLD if s in ALL else root,s)


def control(root,s):
    return (OLD/'fast' if s in ALL else root)/f'stability_{s}_{FAST}.csv'


def walk(root,out):
    rows,summary = [],[]
    for mode in MODES:
        data = read(root/f'walk_{mode}.csv')
        assert len(data)==N*len(PILOT)
        stats = []
        for i,s in enumerate(PILOT):
            sample = data[i*N:(i+1)*N]
            assert [int(r['step']) for r in sample]==list(range(1,N+1))
            assert {int(r['seed']) for r in sample}=={s}
            short = read(control(root,s) if mode=='control' else root/f'screen_{mode}_{s}.csv')
            for j in (1,2):
                assert sample[j*250-1]['xv_sha256']==short[j]['xv_sha256']
            step,cum,peak,kin,cm = np.array([[float(r[k]) for r in sample] for k in
                                              'step_rms_nm sum_rms_nm sum_max_nm Kcm_kJ_mol com_nm'.split()])
            assert np.isfinite(step+cum+peak+kin+cm).all()
            # Kinetic energy of the global translation immediately before the
            # next removal. Exclude the large initial preparation transient.
            interval = 0 if mode=='nocm' else 100 if mode.endswith('100') else 1
            resets = kin[interval-1::interval] if interval else []
            loss = np.mean(resets)*500000/interval if interval else 0.
            x = [step.mean(),step[-100:].mean(),cum[-1],peak[-1],kin.mean(),kin.max(),cm[-1],loss]
            stats.append(x)
            rows.append([mode,s,*x])
        summary.append([mode,*np.mean(stats,axis=0)])
    fields = 'step_nm last100_step_nm sum_nm max_nm mean_Kcm max_Kcm end_cm_nm removal_proxy_kJ_mol_ns'
    report(out/'walk.csv','arm seed '+fields,rows)
    report(out/'walk_means.csv','arm '+fields,summary)
    rows = []
    for mode in ['control','carry']:
        data = read(root/f'free_{mode}.csv')
        assert len(data)==36 and not any(int(r['velocity_changes']) for r in data)
        for shift in [0.,-2.,16.]:
            for i in [1,100,1000,10000]:
                sample = [r for r in data if float(r['shift_nm'])==shift and int(r['step'])==i]
                assert [int(r['seed']) for r in sample]==list(PILOT)
                rows.append([mode,shift,i,np.mean([float(r['rms_nm']) for r in sample]),
                             max(float(r['max_nm']) for r in sample)])
    report(out/'free.csv','arm shift_nm step mean_rms_nm max_nm',rows)


def translation(data):
    t,k,d = np.array([[float(r[field]) for r in data] for field in ['ps','Kcm_kJ_mol','displacement_nm']])
    assert np.isfinite(t+k+d).all() and min(k)>=0 and min(d)>=0
    return [k[0],k[1:].mean(),k[1:].max(),d[-1],d.max(),np.polyfit(t/1000,k,1)[0]]


TRANS = 'initial_Kcm mean_Kcm peak_Kcm end_cm_nm max_cm_nm slope_Kcm'


def screen(root,out):
    rows,summary = [],[]
    slopes,trans = {},[]
    for mode in MODES:
        for s in PILOT:
            if mode=='control':
                data = read(control(root,s))[:401]
            else:
                data = read(root/f'screen_{mode}_{s}.csv')
                trans.append([mode,s,*translation(data)])
            assert len(data)==401
            stats = fit(data,start(root,s),0,200)
            rows.append([mode,s,*stats])
            slopes[mode,s] = stats[0]
        x = np.array([slopes[mode,s] for s in PILOT])
        ref = np.array([slopes['control',s] for s in PILOT])
        summary.append([mode,*x,x.mean(),abs(x).mean(),(x-ref).mean(),sum(abs(x)<abs(ref))])
    report(out/'screen.csv','arm seed '+STATS,rows)
    report(out/'screen_means.csv','arm seed101 seed202 seed303 mean abs_mean delta wins',summary)
    report(out/'translation.csv','arm seed '+TRANS,trans)
    contrasts = []
    for a,b in [('control','cm100'),('control','nocm'),('control','carry'),('control','central'),
                ('carry','bond'),('cm100','carry100'),('cm100','central100'),('carry100','bond100'),
                ('carry100','both100'),('bond100','all100'),('central100','all100')]:
        diffs = [slopes[b,s]-slopes[a,s] for s in PILOT]
        contrasts.append([a,b,*diffs,np.mean(diffs)])
    report(out/'contrasts.csv','control test seed101 seed202 seed303 mean_delta',contrasts)


def path(root,seed,mode):
    if mode=='control':
        return control(root,seed)
    return root/f'{"long" if mode==CHOSEN else "factor"}_{mode}_{seed}.csv'


def matched(root,out):
    # Paired seed resampling. Signed trend and typical magnitude answer different questions.
    rows,means,pairs,cm = [],[],[],[]
    slopes = {}
    windows = [(0,1000),(0,500),(500,1000),(100,1000),(.5,1000)]
    for s in SEEDS:
        initial = start(root,s)
        for mode in (['control','bond100','cm100','bond'] if s in PILOT else ['control','bond100']):
            data = read(path(root,s,mode))
            assert len(data)==len({r['xv_sha256'] for r in data})==(1001 if mode=='bond' else 2001)
            if mode!='control':
                cm.append([mode,s,*translation(data)])
                if s in PILOT:
                    short = read(root/f'screen_{mode}_{s}.csv')
                    assert all(r['xv_sha256']==q['xv_sha256'] for r,q in zip(data,short))
            for lo,hi in windows:
                if mode=='bond' and hi>500:
                    continue
                stats = fit(data,initial,lo,hi)
                rows.append([mode,s,lo,hi,*stats])
                slopes[mode,s,lo,hi] = stats[0]
    rng = np.random.default_rng(11011)
    for lo,hi in windows:
        for group,seeds in [('all',SEEDS),('pilot',PILOT),('holdout',SEEDS[3:]),('new',NEW)]:
            refs = [('control','bond100')]
            if group=='pilot':
                refs.extend([('control','cm100'),('cm100','bond100')])
                if hi==500:
                    refs.extend([('control','bond'),('bond','bond100')])
            for a,b in refs:
                x,y = [np.array([slopes[v,s,lo,hi] for s in seeds]) for v in (a,b)]
                change = abs(y)-abs(x)
                if group=='all':
                    for seed,u,v in zip(seeds,x,y):
                        pairs.append([seed,lo,hi,u,v,v-u,abs(v)-abs(u),100*(abs(v/u)-1)])
                boot = rng.choice(change,size=(20000,len(seeds))).mean(axis=1)
                means.append([group,a,b,lo,hi,len(seeds),x.mean(),y.mean(),abs(x).mean(),abs(y).mean(),
                              change.mean(),100*change.mean()/abs(x).mean(),sum(change<0),
                              *np.percentile(boot,[2.5,97.5])])
    report(out/'drift.csv','arm seed start_ps end_ps '+STATS,rows)
    report(out/'drift_pairs.csv','seed start_ps end_ps V10F V11 delta abs_delta abs_pct',pairs)
    report(out/'means.csv','group ref arm start_ps end_ps n signed_ref signed_test abs_ref abs_test abs_delta abs_pct wins boot_low boot_high',means)
    report(out/'long_translation.csv','arm seed '+TRANS,cm)


def timed_trace(source,v):
    from bench_origin import BASE, CM, V11
    if v==BASE:
        return V2/f'ns_stability_101_{BASE}.csv'
    return path(source,101,{FAST:'control',CM:'cm100',V11:'bond100'}[v])


def summarize(source,out):
    from bench_origin import BATCHES, BASE, CM, LABEL, NAMES, V11, orders
    from energy_report import alternating, frames, broad, pair_test, timing
    walk(source,out)
    screen(source,out)
    matched(source,out)
    timing(source,out,NAMES,BATCHES,[(BASE,FAST),(BASE,V11),(FAST,CM),(FAST,V11),(CM,V11)],LABEL,orders)
    alternating(source,out,V11,'alternate_','V11',LABEL,[BASE,FAST,CM],timed_trace)
    frames(source,out,NAMES,LABEL,['reference',FAST,'stock'])
    pair_test(source,out,['pair_'+v for v in (FAST,V11)])
    broad(source,out,[FAST,V11],LABEL)
