"""Reduce paired runtimes, matched 1 ns trajectories and GPU derivative checks."""
import csv
import hashlib
from pathlib import Path
import statistics as st

import numpy as np

BASE = 'wg128-narrow-dual-wide-center-motion-rank'
MAIN = BASE+'-far8'
V2 = Path(__file__).resolve().parents[1]/'results/v2'
STAGES = ('pilot','paired','retry','wide')


def read(file):
    with Path(file).open() as f:
        return list(csv.DictReader(f))


def report(file, columns, rows):
    with file.open('x') as f:
        w = csv.writer(f)
        w.writerow(columns.split())
        w.writerows(rows)


def timings(source, out):
    pairs, table = [], []
    rng = np.random.default_rng(8355)
    for stage in STAGES:
        rows = [r for r in read(source/(stage+'.csv')) if int(r['round']) >= 0]
        by_key = {(r['round'],r['variant']):r for r in rows}
        assert len(rows) == len(by_key)
        for name in sorted(set(r['variant'] for r in rows)-{BASE}):
            group = [r for r in rows if r['variant']==name]
            assert len(group)==(2 if stage=='pilot' else 8)
            for metric in ('wall_s','loop_s'):
                controls, trials, changes = [], [], []
                for r in group:
                    c = by_key[r['round'],BASE]
                    a,b = float(c[metric]),float(r[metric])
                    assert c['steps']==r['steps'] and c.get('seed')==r.get('seed')
                    controls.append(a)
                    trials.append(b)
                    change = 100*(1-b/a)
                    changes.append(change)
                    pairs.append([stage,name,metric,r['round'],r.get('seed',101),
                                  c['order'],r['order'],a,b,change])
                ci = ['', '']
                if len(group)>=8:
                    samples = rng.choice(changes, size=(20000,len(group)))
                    ci = np.percentile(np.median(samples, axis=1), [2.5,97.5])
                table.append([stage,name,metric,len(group),r['steps'],st.median(controls),
                              st.median(trials),st.median(changes),sum(c>0 for c in changes),
                              min(changes),max(changes),*ci])
    report(out/'pairs.csv','stage variant metric round seed base_order test_order base_s test_s saving_pct',pairs)
    report(out/'timings.csv','stage variant metric n steps base_s test_s median_saving_pct wins min_pct max_pct boot_low boot_high',table)


def trajectories(source, out):
    rows = []
    for seed in (101,202):
        ref = read(V2/f'ns_stability_{seed}_{BASE}.csv')
        split = read(source/f'stability_{seed}_{MAIN}.csv')
        with np.load(V2/f'initial_{seed}.npz') as init:
            digest = hashlib.sha256(init['x'].tobytes()+init['v'].tobytes()).hexdigest()
        assert digest == ref[0]['xv_sha256'] == split[0]['xv_sha256']
        for label, data in [('V2',ref),('far8',split)]:
            ps,e,g = np.array([[float(r[k]) for r in data] for k in
                              ('ps','total_kJ_mol','max_constraint_nm')])
            assert np.array_equal(ps,np.arange(2001)/2) and np.isfinite(e+g).all()
            assert np.all(g>=0) and len({r['xv_sha256'] for r in data})==2001
            for lo,hi in [(0,1000),(0,100),(0,500),(500,1000)]:
                sel = (ps>=lo)&(ps<=hi)
                t = ps[sel]/1000
                line = np.polyfit(t,e[sel],1)
                rms = np.std(e[sel]-np.polyval(line,t))
                rows.append([seed,label,lo,hi,len(t),line[0],rms,g[sel].max(),e[sel][-1]-e[sel][0]])
    report(out/'drift.csv','seed variant start_ps end_ps samples slope_kJ_mol_ns residual_rms_kJ_mol max_constraint_nm net_change_kJ_mol',rows)


    averages = []
    for lo,hi in [(0,1000),(0,100),(0,500),(500,1000)]:
        slopes = [[r[5] for r in rows if r[1:4]==[label,lo,hi]] for label in ('V2','far8')]
        a,b = map(st.mean,slopes)
        averages.append([lo,hi,len(slopes[0]),a,b,b-a,100*(b/a-1)])
    report(out/'drift_means.csv','start_ps end_ps seeds v2_kJ_mol_ns far8_kJ_mol_ns delta_kJ_mol_ns change_pct',averages)


def pair_test(source, out, names=('pair_v2','pair_far8','pair_wide')):
    # The sampling grid is binary exact. The two adjacent floats at the
    # threshold are reserved for the jump check, not the uniform quadrature.
    rows, details = [], []
    h = 2.**-12
    points = 0.5+np.arange(-64,65)*h
    for name in names:
        records = read(source/(name+'.csv'))
        arrays = []
        for sweep in ['forward','reverse']:
            sample = {float(r['r_nm']):r for r in records if r['sweep']==sweep}
            assert len(sample)==139
            f, e = np.array([[float(sample[x][col]) for x in points]
                             for col in ('force_kJ_mol_nm','energy_kJ_mol')])
            arrays.append((f,e))
            work = np.trapezoid(f,dx=h)
            f0 = f[64]
            left,right = [float(sample[x]['force_kJ_mol_nm']) for x in (0.5-2.**-25,0.5+2.**-24)]
            net = max(float(r['net_kJ_mol_nm']) for r in sample.values())
            assert all(float(sample[x]['energy_kJ_mol'])==0. and float(sample[x]['force_kJ_mol_nm'])==0.
                       for x in (1.,1.+2.**-20))
            # V'(r)=F_x on the first charge. Use a fourth-order central difference.
            for spacing in (1,2,4,8):
                mid = np.arange(2*spacing,129-2*spacing)
                d = spacing
                derivative = (e[mid-2*d]-8*e[mid-d]+8*e[mid+d]-e[mid+2*d])/(12*h*d)
                err = derivative-f[mid]
                for i,v in zip(mid,derivative):
                    details.append([name,sweep,d*h,points[i],f[i],v,v-f[i]])
                rows.append([name,sweep,h*d,len(mid),np.linalg.norm(err)/np.linalg.norm(f[mid]),
                             abs(err).max(),err[len(err)//2],f0,left,right,net,work,e[-1]-e[0],
                             work-(e[-1]-e[0]),np.max(np.abs(f-arrays[0][0])),np.max(np.abs(e-arrays[0][1]))])
    report(out/'gradient.csv','variant sweep h_nm samples relative_l2 max_abs center_error center_force left_force right_force net_force work_kJ_mol dE_kJ_mol work_minus_dE_kJ_mol reverse_force_diff reverse_energy_diff',rows)
    report(out/'derivative.csv','variant sweep h_nm r_nm force_kJ_mol_nm dE_dr_kJ_mol_nm residual',details)


def factors(out):
    # Compute S - (U-rU') with binary32 coefficients and continuous arithmetic.
    from radial_scan import TABLE, fit, unpack
    import json
    data = json.loads(TABLE.read_text())
    c,k,p = unpack(data, 'hybrid_potential',7)
    r = (np.arange(131072)+0.5)/131072
    z = r-c+k*r*r
    required = p(z)**2 - 2*r*p(z)*p.deriv()(z)*(1+2*k*r)
    c,k,p = unpack(data,'dual_scale',6)
    old = p(r-c+k*r*r)**2
    far = fit(8,0.,0.75,0.5)[2]
    new = np.where(r>=0.5,far(r-0.75)**2,old)
    rows = []
    for name,force in (('V2',old),('far8',new)):
        for lo,hi in [(0,1),(0,0.5),(0.5,1)]:
            err = (force-required)[(r>=lo)&(r<hi)]
            rows.append([name,lo,hi,len(err),np.sqrt(np.mean(err**2)),abs(err).max()])
    report(out/'consistency.csv','variant from_nm to_nm n rms_S_minus_U_plus_r_dU max_abs',rows)
    jump = far(-0.25)**2-p(0.5-c+0.25*k)**2
    report(out/'join.csv','r_nm continuous_jump_S continuous_jump_U',[[0.5,jump,0.]])


def alternating(source,out):
    rows = read(source/'interleave.csv')
    assert len(rows)==66
    result = []
    for label,name in [('V2',BASE),('far8',MAIN)]:
        fn = V2/f'ns_stability_101_{BASE}.csv' if name==BASE else source/f'stability_101_{MAIN}.csv'
        long = read(fn)
        blocks = [r for r in rows if r['variant']==name]
        assert [int(r['block']) for r in blocks]==list(range(-1,32))
        assert sum(int(r['order']) for r in blocks[1:])==16
        matches = sum(r['xv_sha256']==long[int(r['step'])//250]['xv_sha256'] for r in blocks)
        series = [float(r['loop_s']) for r in blocks[1:]]
        if name==BASE:
            ref = np.array(series)
        saving = 100*(1-np.array(series)/ref)
        result.append([label,len(series),matches,len(blocks),sum(series),st.median(series),
                       st.median(saving),sum(saving>0),*np.percentile(saving,[25,75])])
    report(out/'alternating.csv','variant blocks digest_matches digest_total total_s median_s median_saving_pct wins p25_saving_pct p75_saving_pct',result)


def summarize(source,out):
    timings(source,out)
    trajectories(source,out)
    pair_test(source,out)
    alternating(source,out)
    factors(out)
