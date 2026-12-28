"""Check the optimized V10 dispatch against the original numerical path."""
import numpy as np

from confirm_energy import ALL, BASE, V9, V10, FAST, LABEL, NAMES, BATCHES
from energy_report import alternating, digest, fit, trace, read, report, STATS, timing
from probe_schedule import OPTIONS
from joint_report import frames, broad, pair_test


def schedule(source,out):
    frames(source,out,[V9,FAST],LABEL,['reference',V9,'stock'])
    pair_test(source,out,['pair_'+v for v in (V9,FAST)])
    broad(source,out,[V9,FAST],LABEL)
    timing(source,out,NAMES,BATCHES,[(BASE,V9),(BASE,FAST),(V9,FAST)],LABEL)
    alternating(source,out,FAST,'fast_vs_','V10F')
    components = read(source/'kernel.csv')
    rows = []
    for v in OPTIONS:
        small = read(source/f'pilot_{v}.csv')
        full = read(trace(source.parent,101,V10))
        assert len(small)==41
        hits = sum(x['xv_sha256']==y['xv_sha256'] for x,y in zip(small,full))
        times = {r['kernel']:float(r['us_step']) for r in components if r['variant']==v}
        assert hits==41
        assert ('applyShakeToPositions' not in times)==(v in (FAST,V9+'-joined'))
        rows.append([v.split('-')[-1],hits,times['integrateVerletPart2'],
                     times['applySettleToPositions'],times.get('applyShakeToPositions',0)])
    report(out/'pilot.csv','arm matches velocity_us_step settle_or_joined_us_step shake_us_step',rows)


def repeat(source,out):
    original = source.parent
    rows = []
    for seed in ALL:
        x = read(trace(original,seed,V9))
        y = read(trace(original,seed,V10))
        z = read(trace(source,seed,FAST))
        assert len(x)==len(y)==len(z)==2001
        matches = sum(r['xv_sha256']==s['xv_sha256'] for r,s in zip(y,z))
        max_dE = max(abs(float(r['total_kJ_mol'])-float(s['total_kJ_mol'])) for r,s in zip(y,z))
        for lo,hi in [(0,1000),(0,500),(500,1000),(100,1000)]:
            a,b,c = [fit(d,digest(original,seed),lo,hi) for d in (x,y,z)]
            rows.append([seed,lo,hi,matches,max_dE,a[0],b[0],*c,c[0]-a[0],100*(c[0]/a[0]-1)])
    report(out/'repeat.csv','seed start_ps end_ps matches max_abs_energy_diff_kJ_mol V9 V10 '+STATS+' delta pct',rows)
    summary = []
    rng = np.random.default_rng(10202)
    for lo,hi in [(0,1000),(0,500),(500,1000),(100,1000)]:
        for label,seeds in [('all',ALL),('holdout',ALL[3:]),('new',ALL[5:])]:
            take = [r for r in rows if r[1:3]==[lo,hi] and r[0] in seeds]
            x,y = np.array([[r[5],r[7]] for r in take]).T
            boot = rng.choice(y-x,size=(20000,len(seeds))).mean(axis=1)
            summary.append([label,lo,hi,len(seeds),x.mean(),y.mean(),100*(y.mean()/x.mean()-1),
                            sum(abs(y)<abs(x)),*np.percentile(boot,[2.5,97.5])])
    report(out/'means.csv','group start_ps end_ps n V9 V10F pct wins boot_low boot_high',summary)
