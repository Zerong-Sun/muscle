"""V10 paired full trajectories and one-factor energy diagnostics. NumPy only."""
from hashlib import sha256

import numpy as np

from bench_energy import BATCHES, NAMES, LABEL
from fp_report import timing, trace as previous_trace
from joint_report import V2, read, report, frames, broad, pair_test
from long_energy import ALL, SEEDS, BASE, V9, V10
from validate_energy import AUDIT
from ablate_energy import FACTORS
from replay_energy import MODES, COUNT, FIELDS
from free_energy import VARIANTS
from screen_energy import ARMS

OLD = V2.parent/'v9'
PILOT = SEEDS[:3]


def trace(source,seed,name):
    if seed in SEEDS and name in [BASE,V9]:
        return previous_trace(OLD,seed,name)
    return source/f'stability_{seed}_{name}.csv'


def digest(source,seed):
    folder = V2 if seed in SEEDS[:2] else OLD if seed in SEEDS else source
    with np.load(folder/f'initial_{seed}.npz') as state:
        return sha256(state['x'].tobytes()+state['v'].tobytes()).hexdigest()


def fit(data,start,lo,hi):
    assert data[0]['xv_sha256']==start
    t,e,g = np.array([[float(r[k]) for r in data] for k in ('ps','total_kJ_mol','max_constraint_nm')])
    assert np.isfinite(e+g).all() and min(g)>=0
    ix = (t>=lo)&(t<=hi)
    assert np.array_equal(t[ix],np.arange(2*lo,2*hi+1)*.5)
    x,y = t[ix]/1000,e[ix]
    line = np.polyfit(x,y,1)
    return [line[0],np.std(y-np.polyval(line,x)),max(g[ix]),y[-1]-y[0]]


STATS = 'slope_kJ_mol_ns residual_rms_kJ_mol max_constraint_nm net_kJ_mol'


def drift(source,out):
    rows,averages,pairs = [],[],[]
    values = {}
    windows = [(0,1000),(0,500),(500,1000),(100,1000)]
    for seed in ALL:
        for variant in (V9,V10):
            data = read(trace(source,seed,variant))
            assert len(data)==len({r['xv_sha256'] for r in data})==2001
            for lo,hi in windows:
                stats = fit(data,digest(source,seed),lo,hi)
                rows.append([LABEL[variant],seed,lo,hi,*stats])
                values[seed,lo,hi,variant] = stats[0]
    rng = np.random.default_rng(1010)
    for lo,hi in windows:
        for group,seeds in [('all',ALL),('pilot',PILOT),('holdout',ALL[3:]),('new',ALL[5:])]:
            x,y = [np.array([values[s,lo,hi,v] for s in seeds]) for v in (V9,V10)]
            delta = y-x
            boot = rng.choice(delta,size=(20000,len(seeds))).mean(axis=1)
            averages.append([group,lo,hi,len(x),x.mean(),y.mean(),delta.mean(),100*delta.mean()/x.mean(),
                             abs(x).mean(),abs(y).mean(),sum(abs(y)<abs(x)),*np.percentile(boot,[2.5,97.5])])
            if group=='all':
                for seed,a,b in zip(seeds,x,y):
                    pairs.append([seed,lo,hi,a,b,b-a,100*(b/a-1)])
    report(out/'drift.csv','mode seed start_ps end_ps '+STATS,rows)
    report(out/'means.csv','group start_ps end_ps n V9 V10 delta pct abs_V9 abs_V10 wins boot_low boot_high',averages)
    report(out/'drift_pairs.csv','seed start_ps end_ps V9 V10 delta pct',pairs)


def screen(source,out):
    records,summary,effects = [],[],[]
    arms = ['control',*ARMS,'half10']
    slopes = {}
    for seed in PILOT:
        control = read(trace(source,seed,V9))[:201]
        for arm in arms:
            data = control if arm=='control' else read(source/f'screen_{arm}_{seed}.csv')
            assert len(data)==201
            stats = fit(data,digest(source,seed),0,100)
            fs = 1 if arm in ('half','half10') else 2
            same = sum(a['xv_sha256']==b['xv_sha256'] for a,b in zip(data,control))
            records.append([seed,arm,fs,100000//fs,*stats,same])
            slopes[seed,arm] = stats[0]
    for arm in arms:
        ref = 'both' if arm=='half10' else 'control'
        x,y = [np.array([slopes[s,k] for s in PILOT]) for k in [ref,arm]]
        summary.append([arm,ref,*y,y.mean(),np.std(y,ddof=1),(y-x).mean(),sum(abs(y)<abs(x))])
    for s in PILOT:
        a,b,c,d = [slopes[s,k] for k in ['control','torque','impulse','both']]
        effects.append([s,b-a,c-a,d-c,d-b,d-a,d-c-b+a])
    report(out/'screen.csv','seed arm fs steps '+STATS+' identical_frames',records)
    report(out/'screen_means.csv','arm ref seed101 seed202 seed303 mean sd delta wins',summary)
    report(out/'interaction.csv','seed torque impulse torque_after_impulse impulse_after_torque joint interaction',effects)


def ablation(source,out):
    rows,effects = [],[]
    for seed in PILOT:
        slopes = []
        for arm in ['control',*FACTORS,'both']:
            variant = V9 if arm=='control' else V9+'-'+arm
            data = read(trace(source,seed,variant))
            if arm in FACTORS:
                assert len(data)==1001
                pilot = read(source/f'screen_{arm}_{seed}.csv')
                assert all(a['xv_sha256']==b['xv_sha256'] for a,b in zip(data,pilot))
            stats = fit(data,digest(source,seed),0,500)
            rows.append([seed,arm,*stats])
            slopes.append(stats[0])
        a,b,c,d = slopes
        effects.append([seed,b-a,c-a,d-c,d-b,d-a,d-c-b+a])
    report(out/'factor500.csv','seed arm '+STATS,rows)
    report(out/'interaction500.csv','seed torque impulse torque_after_impulse impulse_after_torque joint interaction',effects)


def impulses(source,out,prefix):
    raw = read(source/f'{prefix}_control.csv')
    assert [(int(r['seed']),int(r['frame'])) for r in raw]==[(s,i) for s in PILOT for i in range(COUNT)]
    rows = []
    for arm in MODES:
        data = read(source/f'{prefix}_{arm}.csv')
        assert len(data)==len(raw)
        for a,b in zip(raw,data):
            assert all(a[k]==b[k] for k in ('seed','frame','source_hash','input_hash','max_write_nm'))
            assert 0<=float(b['max_write_nm'])<2e-6
            assert (a['force_hash']==b['force_hash'])==(arm!='kahan')
        x = np.array([[float(r[k]) for k in FIELDS] for r in data])
        assert np.isfinite(x).all()
        rows.append([arm,len(x),*x.mean(axis=0),sum(a['output_hash']==b['output_hash'] for a,b in zip(raw,data)),
                     max(float(r['max_write_nm']) for r in data)])
    report(out/f'{prefix}.csv','arm frames '+' '.join(FIELDS)+' identical_outputs max_write_nm',rows)


def replay(source,out):
    for prefix in ['replay','isolated']:
        impulses(source,out,prefix)
    a,b = [read(source/f'{prefix}_control.csv') for prefix in ['replay','isolated']]
    assert all(x['input_hash']==y['input_hash'] and x['force_hash']==y['force_hash'] for x,y in zip(a,b))
    rows = []
    for arm in VARIANTS:
        data = read(source/f'free_{arm}.csv')
        assert len(data)==36
        for r in data:
            assert r['device']=='Apple M2 Pro'
            if int(r['step'])==0:
                assert int(r['changed'])==0
            if arm=='impulse' or float(r['dt_ps'])==1/512:
                assert int(r['changed'])==float(r['delta_kinetic_kJ_mol'])==0
        for dt in (.002,.001,1/512):
            for i in (1,10,1000):
                selected = [r for r in data if int(r['step'])==i and float(r['dt_ps'])==dt]
                assert [int(r['seed']) for r in selected]==list(PILOT)
                rows.append([arm,dt,i,*[int(r['changed']) for r in selected],
                             max(float(r['max_abs_nm_ps']) for r in selected),
                             np.mean([float(r['delta_kinetic_kJ_mol']) for r in selected])])
    report(out/'free.csv','arm dt_ps step changed101 changed202 changed303 max_abs_nm_ps mean_delta_kJ_mol',rows)


def alternating(source,out,candidate=V10,prefix='interleave_',title='V10',
                labels=LABEL,refs=(BASE,V9),lookup=None):
    rows = []
    for ref in refs:
        raw = read(source/(prefix+labels[ref]+'.csv'))
        assert len(raw)==130
        data = []
        for v in (ref,candidate):
            folder = source if candidate==V10 or v==candidate else source.parent
            long = read(lookup(source,v) if lookup else trace(folder,101,v))
            short = [r for r in raw if r['variant']==v]
            assert [int(r['block']) for r in short]==list(range(-1,64))
            for i,r in enumerate(short,1):
                assert int(r['step'])==250*i and r['xv_sha256']==long[i]['xv_sha256']
            data.append(short[1:])
        a,b = data
        assert sum(int(r['order']) for r in a)==32
        assert all(int(x['order'])+int(y['order'])==1 for x,y in zip(a,b))
        for order in ('both','0','1'):
            times = np.array([[float(r['loop_s']) for r in pair] for pair in zip(a,b)
                              if order=='both' or pair[1]['order']==order])
            changes = 100*(times[:,1]/times[:,0]-1)
            rows.append([labels[ref],order,len(changes),sum(changes<0),*times.sum(axis=0),
                         *np.percentile(changes,[25,50,75])])
    report(out/'alternating.csv',f'control test_order n wins control_s {title}_s p25_pct median_pct p75_pct',rows)


def summarize(source,out):
    screen(source,out)
    ablation(source,out)
    drift(source,out)
    replay(source,out)
    frames(source,out,AUDIT,LABEL,['reference',V9,'stock'])
    pair_test(source,out,['pair_'+v for v in (V9,V10)])
    broad(source,out,[V9,V10],LABEL)
    timing(source,out,NAMES,BATCHES,[(BASE,V9),(BASE,V10),(V9,V10)],LABEL)
    alternating(source,out)
