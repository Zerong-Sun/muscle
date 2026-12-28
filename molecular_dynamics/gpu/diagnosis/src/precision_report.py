"""V12 offline reduction. The unit of replication is always one initial velocity seed."""
from hashlib import sha256
import io
import zipfile
import numpy as np

from energy_report import V2, read, fit, report, STATS, digest, alternating, frames, pair_test, broad, timing
from origin_report import translation, TRANS
from long_precision import NEW, OLD_SEEDS, SEEDS
from confirm_precision import PILOT, CHOSEN
from replay_precision import STEPS, TRIALS
from work_precision import COUNT
from bench_precision import BASE, FAST, V11, V12, NAMES, LABEL, BATCHES, REFS, COMPARE, orders

PREV=V2.parent/'v11'
BASELINE='bond100'
FACTOR=('allforce','sync')
SHORT={'tight':300,'allforce':300,'local':200,'mesh':200,'realspace':200,'sync':300}
ROTOR=('bond100','tight','sync','refit','close')
WATER=('bond100','allforce','sync','close')
PROTEIN=('bond100','allforce','tight','close')
WINDOWS=[(0,1000),(0,500),(500,1000),(100,1000),(.5,1000)]


def start(root,s):
    return digest((V2.parent/'v10' if s<=808 else PREV) if s in OLD_SEEDS else root,s)


def path(root,s,arm):
    if arm==BASELINE:
        if s in OLD_SEEDS:
            return PREV/f'long_bond100_{s}.csv'
        return root/f'extra_bond100_{s}.csv'
    return root/f'{"confirm" if arm==CHOSEN else "compare"}_{arm}_{s}.csv'


def long_runs(root,out):
    detailed,means,pairs,com=[],[],[],[]
    slopes={}
    for s in SEEDS:
        for arm in (BASELINE,CHOSEN,*(FACTOR if s in PILOT else ())):
            data=read(path(root,s,arm))
            assert len(data)==len({r['xv_sha256'] for r in data})==2001
            com.append([arm,s,*translation(data)])
            if arm in FACTOR:
                pilot=read(root/f'screen_{arm}_{s}.csv')
                assert [r['xv_sha256'] for r in data[:len(pilot)]]==[r['xv_sha256'] for r in pilot]
            for lo,hi in WINDOWS:
                stats=fit(data,start(root,s),lo,hi)
                detailed.append([arm,s,lo,hi,*stats])
                slopes[arm,s,lo,hi]=stats[0]
    rng=np.random.default_rng(12012)
    for lo,hi in WINDOWS:
        for label,seeds in [('all',SEEDS),('pilot',PILOT),('holdout',SEEDS[3:]),('new',NEW)]:
            contrasts=[(BASELINE,CHOSEN)]
            if label=='pilot':
                contrasts.extend([(BASELINE,'allforce'),(BASELINE,'sync'),('sync',CHOSEN)])
            for ref,test in contrasts:
                x,y=[np.array([slopes[v,s,lo,hi] for s in seeds]) for v in (ref,test)]
                change=abs(y)-abs(x)
                if label=='all':
                    pairs.extend([s,lo,hi,u,v,v-u,abs(v)-abs(u),100*(abs(v/u)-1)] for s,u,v in zip(seeds,x,y))
                idx=rng.integers(len(seeds),size=(20000,len(seeds)))
                boot=change[idx].mean(axis=1)
                signed=y[idx].mean(axis=1)
                means.append([label,ref,test,lo,hi,len(x),x.mean(),y.mean(),abs(x).mean(),abs(y).mean(),
                              change.mean(),100*change.mean()/abs(x).mean(),sum(change<0),
                              *np.percentile(boot,[2.5,97.5]),*np.percentile(signed,[2.5,97.5])])
    report(out/'drift.csv','arm seed start_ps end_ps '+STATS,detailed)
    report(out/'drift_pairs.csv','seed start_ps end_ps V11 V12 delta abs_delta abs_pct',pairs)
    report(out/'means.csv','group ref arm start_ps end_ps n signed_ref signed_test abs_ref abs_test abs_delta abs_pct wins boot_low boot_high signed_low signed_high',means)
    report(out/'translation.csv','arm seed '+TRANS,com)


def screen(root,out):
    rows,means=[],[]
    for ps in (200,300):
        for arm in [BASELINE,*[a for a in SHORT if SHORT[a]>=ps],CHOSEN]:
            slopes=[]
            for seed in PILOT:
                if arm in SHORT:
                    raw=read(root/f'screen_{arm}_{seed}.csv')
                    assert len(raw)==2*SHORT[arm]+1
                else:
                    raw=read(path(root,seed,arm))
                stats=fit(raw,start(root,seed),0,ps)
                rows.append([arm,seed,ps,*stats])
                slopes.append(stats[0])
            slopes=np.array(slopes)
            if arm==BASELINE:
                baseline=slopes
            means.append([arm,ps,*slopes,slopes.mean(),abs(slopes).mean(),sum(abs(slopes)<abs(baseline))])
    report(out/'screen.csv','arm seed end_ps '+STATS,rows)
    report(out/'screen_means.csv','arm end_ps seed101 seed202 seed303 mean abs_mean wins',means)


def readback(root,out):
    rows,summary=[],[]
    with np.load(root/'readings.npz') as data:
        def tensor(arm,kind):
            key=data[arm+'_'+kind].item()
            raw=data[key]
            assert raw.shape==(len(PILOT)*len(STEPS),8867,3) and np.isfinite(raw).all()
            assert sha256(raw.tobytes()).hexdigest()==key
            return raw
        reference=tensor('reference','full')
        er=data['reference_energy_full']
        coord=data['coord']
        assert coord.shape==reference.shape and np.isfinite(coord).all()
        low=coord-coord.astype(np.float32).astype(float)
        assert np.all(np.max(abs(low),axis=(1,2))>0)
        ref_norm=np.linalg.norm(reference)
        high=tensor(BASELINE,'high')
        for arm in ('reference',*TRIALS):
            f0=tensor(arm,'high')
            f=tensor(arm,'full')
            energy=data[arm+'_energy_full']
            assert np.isfinite(energy).all() and np.isfinite(data[arm+'_energy_high']).all()
            if arm!='reference':
                assert np.array_equal(f0,high)
            if arm in (BASELINE,'sync','close','tight'):
                assert np.array_equal(f,f0)
            else:
                assert (np.count_nonzero(f-f0,axis=(1,2))>0).all()
            for j in range(len(reference)):
                rows.append([arm,PILOT[j//len(STEPS)],STEPS[j%len(STEPS)],abs(low[j]).max(),
                             np.count_nonzero(f[j]-f0[j]),np.linalg.norm(f[j]-reference[j])/np.linalg.norm(reference[j]),
                             abs(f[j]-reference[j]).max(),energy[j]-er[j],energy[j]-data[arm+'_energy_high'][j]])
            summary.append([arm,np.count_nonzero(f-f0),np.linalg.norm(f-reference)/ref_norm,
                            np.max(abs(f-reference)),np.max(abs(energy-er))])
    report(out/'readback.csv','arm seed step max_low_nm changed rel_l2 max_force_error energy_error energy_delta',rows)
    report(out/'readback_means.csv','arm changed rel_l2 max_force_error max_energy_error',summary)


def diagnostics(root,out):
    rows,mean,rotors=[],[],[]
    with zipfile.ZipFile(root/'steps.zip') as z:
        def raw(kind,arm):
            return np.genfromtxt(io.BytesIO(z.read(f'{kind}_{arm}.csv')),names=True,delimiter=',')
        for arm in ROTOR:
            data=raw('rotor',arm)
            assert len(data)==603
            for s in PILOT:
                a=data[data['seed']==s]
                assert np.array_equal(a['step'],np.arange(0,20001,100))
                a=a[a['step']>=1000]
                group=[np.polyfit(a['step']/500000,a[k+'_K'],1)[0] for k in ('protein','water')]
                rotors.append([arm,s,*group,max(a['protein_max_nm']),max(a['water_max_nm'])])
        for kind,arms in [('work',PROTEIN),('water',WATER)]:
            for arm in arms:
                data=raw(kind,arm)
                assert len(data)==COUNT*len(PILOT)
                if kind=='water':
                    np.testing.assert_allclose(data['other_work']+data['force_gap'],data['slip']+data['remainder'],atol=1e-12)
                np.testing.assert_allclose(data['impulse_work']-data['length_work']-data['chord_work'],data['other_work'],atol=1e-12)
                for cutoff in (100,2048):
                    group=[]
                    for seed in PILOT:
                        a=data[data['seed']==seed]
                        assert np.array_equal(a['step'],np.arange(1,COUNT+1))
                        a=a[(a['step']>cutoff)&(a['step']%100!=0)]
                        def rate(k):
                            return a[k].mean()*500000
                        stats=[a['rms_pm'].mean(),rate('length_work'),rate('other_work')]
                        if kind=='water':
                            stats.extend([rate('force_gap'),rate('slip'),rate('remainder'),
                                          rate('length_work')+rate('other_work')+rate('force_gap'),
                                          a['rms_gap_nm'].mean(),np.median(a['rms_gap_nm'])])
                        assert np.isfinite(stats).all()
                        rows.append([kind,arm,seed,cutoff,len(a),*stats])
                        group.append(stats)
                    mean.append([kind,arm,cutoff,len(a),*np.mean(group,axis=0)])
    fields='skip n mean_rms_pm length other force_gap slip remainder total mean_gap_nm median_gap_nm'
    for name,records,prefix in [('work',rows,'kind arm seed '),('work_means',mean,'kind arm ')]:
        # Blank fields are unmeasured in the non-water probe.
        report(out/(name+'.csv'),prefix+fields,[r+['']*(len((prefix+fields).split())-len(r)) for r in records])
    report(out/'rotor.csv','arm seed protein_slope water_slope protein_max_nm water_max_nm',rotors)


def trace(root,v):
    if v==FAST:
        return V2.parent/'v10/fast'/f'stability_101_{FAST}.csv'
    return path(root,101,{V11:BASELINE,V12:CHOSEN}[v])


def summarize(root,out):
    long_runs(root,out)
    screen(root,out)
    diagnostics(root,out)
    readback(root,out)
    timing(root,out,NAMES,BATCHES,COMPARE,LABEL,orders)
    alternating(root,out,V12,'alternate_','V12',LABEL,REFS,trace)
    frames(root,out,NAMES,LABEL,['reference',V11,'stock'])
    pair_test(root,out,['pair_'+v for v in (V11,V12)])
    broad(root,out,[V11,V12],LABEL)
