"""Offline numerical checks. All changes in time are paired within seed."""
from pathlib import Path
import csv
import random
import numpy as np
from model import LONG_SEEDS, ARCH, OPTIONS, FLAGS, BASE, FAST, FINAL, PILOT, SEEDS

STAGES={'pilot':(PILOT,2,1500,60311),
        'second':(['V13','both','split','direct','both5_48_40_36',*FAST],2,2000,61833),
        'confirm':(FINAL,12,5000,63071),'extend':(FINAL,8,10000,66023),
        'repeat10':(FINAL,12,5000,63071),'repeat20':(FINAL,8,10000,66023),
        'sustained':(FINAL[:2],8,25000,73171)}


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def write(path,header,rows):
    with path.open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def accuracy(F,E,refF,refE):
    assert F.shape==refF.shape==(len(E),8867,3) and E.shape==refE.shape==(len(F),)
    df=F-refF
    du=E-refE
    assert np.isfinite(df).all() and np.isfinite(du).all()
    rel=np.linalg.norm(df.reshape(len(F),-1),axis=1)/np.linalg.norm(refF.reshape(len(F),-1),axis=1)
    return [np.linalg.norm(df)/np.linalg.norm(refF),max(rel),abs(df).max(),du.mean(),du.std(),abs(du).max()]


QUALITY='relative_L2 worst_L2 max_component mean_dU sd_dU max_abs_dU'


def screen(src,out):
    # Identical force arrays and PME energies are stored once per parameter tuple.
    data=np.load(src/'samples.npz')
    ref=np.load(ARCH/'v13/reference.npz')
    rows=[]
    for arm,(p,x,y,z) in OPTIONS.items():
        key=f'{p}_{x}_{y}_{z}'
        F=data['F'+key]
        E=data['E'+arm]
        m=accuracy(F,E,ref['tight_F'][:9],ref['tight_E'][:9])
        if arm=='V13':
            baseline=m
            assert np.array_equal(F,np.load(ARCH/'v13/frame_V12_split.npz')['F'][:9])
        keep=all(m[j]<=baseline[j] for j in (0,1,2,5))
        rows.append([arm,p,x,y,z,x*y*z,p**3,FLAGS[arm],*m,int(keep)])
    write(out/'screen.csv','arm p x y z nodes stencil flags '+QUALITY+' force_and_peak_U',rows)


def held(src,out):
    ref=np.load(src/'truth.npz')
    base=np.load(src/'eval_V13.npz')
    rows=[]
    with np.load(src/'held.npz') as a:
        assert list(a['seeds'])==list(SEEDS) and list(a['steps'])==[250,1250]
        assert a['x'].shape==(16,8867,3) and np.isfinite(a['x']).all()
    for arm in FINAL:
        data=np.load(src/('eval_'+arm+'.npz'))
        for label,f,e in [('total','F','E'),('reciprocal','R','U')]:
            for j,seed in enumerate([*SEEDS,'all']):
                i=slice(2*j,2*j+2) if seed!='all' else slice(None)
                m=accuracy(data[f][i],data[e][i],ref[f][i],ref[e][i])
                df=abs(data[f][i]-base[f][i]).max()
                du=abs(data[e][i]-base[e][i]).max()
                if arm=='tickfive':
                    assert df==0 and (e=='E' or du==0)
                rows.append([arm,label,seed,*m,df,du])
    write(out/'held.csv','arm group seed '+QUALITY+' max_F_vs_V13 max_U_vs_V13',rows)


def paths(src,out):
    rows=[]
    summary=[]
    for arm in FINAL:
        a=np.loadtxt(src/f'paths_{arm}.csv',delimiter=',',skiprows=1).reshape(len(SEEDS),65,4)
        assert np.isfinite(a).all() and np.all(a[:,:,0]==np.array(SEEDS)[:,None])
        assert np.all(a[:,:,1]==np.arange(-32,33)*2.**-10)
        if arm=='V13':
            control=a
        if arm=='tickfive':
            assert np.array_equal(a,control)
        u,d=a[:,:,2],a[:,:,3]
        for stride in (1,2,4):
            h=stride*2.**-10
            y,v=u[:,::stride],d[:,::stride]
            slope=(y[:,:-4]-8*y[:,1:-3]+8*y[:,3:-1]-y[:,4:])/(12*h)
            residual=slope-v[:,2:-2]
            work=h/3*(v[:,0]+v[:,-1]+4*v[:,1::2].sum(axis=1)+2*v[:,2:-1:2].sum(axis=1))
            dif=y[:,-1]-y[:,0]
            for j,seed in enumerate(SEEDS):
                rows.append([arm,seed,h,np.linalg.norm(residual[j])/np.linalg.norm(v[j,2:-2]),
                             work[j],dif[j],work[j]-dif[j]])
            summary.append([arm,h,np.linalg.norm(residual)/np.linalg.norm(v[:,2:-2]),
                            np.sqrt(np.mean((work-dif)**2)),abs(work-dif).max()])
    write(out/'derivative.csv','arm seed h_nm rel_L2 integral delta_U residual',rows)
    write(out/'work.csv','arm h_nm rel_L2 work_rms work_max',summary)


def times(src,out,stages=STAGES):
    rows=[]
    for stage in stages:
        arms,n,steps,seed=STAGES[stage]
        t=read(src/(stage+'.csv'))
        start=0 if stage=='pilot' else -1
        assert len(t)==len(arms)*(n-start)
        rng=random.Random(seed)
        groups=[]
        for i in range(start,n):
            order=arms if i<0 else (rng.sample(arms,len(arms)) if i%2==0 else order[::-1])
            part=t[(i-start)*len(arms):(i+1-start)*len(arms)]
            for j,r in enumerate(part):
                assert int(r['round'])==i and int(r['order'])==j and order[j]==r['arm']
                assert int(r['steps'])==(250 if i<0 else steps) and int(r['seed'])==seed+101*i
                assert 0<float(r['loop_s'])<float(r['wall_s'])
            if i>=0:
                groups.append({r['arm']:r for r in part})
        idx=np.random.default_rng(14000+n).integers(0,n,size=(20000,n))
        for arm in arms:
            for metric in ['wall_s','loop_s']:
                x,y=[np.array([float(g[k][metric]) for g in groups]) for k in ['V13',arm]]
                delta=100*(y/x-1)
                low,high=np.percentile(np.median(delta[idx],axis=1),[2.5,97.5])
                rows.append([stage,arm,metric,n,np.median(x),np.median(y),np.median(delta),low,high,
                             sum(y<x),min(y),max(y)])
    write(out/'times.csv','stage arm metric n V13_s median_s paired_pct low95 high95 wins min_s max_s',rows)


def trace(src,out,sets=('initial','repeat_trace')):
    rows=[]
    for tag in sets:
        path=src if tag=='initial' else src/tag
        m=read(path/'module.csv')
        for arm in sorted({r['variant'] for r in m}):
            d={r['module']:float(r['us_step']) for r in m if r['variant']==arm}
            rec=[d.get('PME_'+k,0.) for k in ['index','spread','fft','mesh','gather']]
            rows.append([tag,arm,*rec,sum(rec),sum(d.values())])
    write(out/'profile.csv','batch arm index spread fft mesh gather reciprocal device_sum',rows)


def longfile(src,arm,seed):
    if arm=='V13' and seed<=505:
        return ARCH/f'v13/long_V12_split_{seed}.csv'
    return src/f'ns_{seed}_{arm}_{arm}_{seed}.csv'


def drift(src,out,seeds=LONG_SEEDS):
    rows=[]
    for seed in seeds:
        for arm in FINAL:
            raw=read(longfile(src,arm,seed))
            t,e,c=[np.array([float(r[k]) for r in raw]) for k in ('ps','total_kJ_mol','max_constraint_nm')]
            assert np.array_equal(t,np.arange(2001)/2) and np.isfinite(e+c).all()
            h=[r['xv_sha256'] for r in raw]
            if arm=='V13':
                control=h
                baseline=e
            assert h[0]==control[0]
            same=sum(a==b for a,b in zip(h,control))
            for start in (0,100,500):
                j=t>=start
                tt=t[j]*.001
                slope,b=np.polyfit(tt,e[j],1)
                rows.append([arm,seed,start,slope,abs(slope),np.std(e[j]-slope*tt-b),c[j].max(),
                             same,abs(e[j]-baseline[j]).max()])
    write(out/'drift.csv','arm seed start_ps slope abs_slope detrended_rms max_constraint_nm same_states peak_delta_E',rows)
    summary=[]
    idx=np.random.default_rng(14211).integers(len(seeds),size=(50000,len(seeds)))
    for start in (0,100,500):
        for arm in FINAL:
            v=np.array([r[3:] for r in rows if r[0]==arm and r[2]==start])
            if arm=='V13':
                ref=v
            d=v[:,1]-ref[:,1]
            lo,hi=np.percentile(d[idx].mean(axis=1),[2.5,97.5])
            summary.append([arm,start,len(v),*v[:,:3].mean(axis=0),v[:,3].max(),int(v[:,4].sum()),
                            d.mean(),lo,hi,sum(d<0)])
    write(out/'means.csv','arm start_ps n signed mean_abs rms max_constraint_nm same_states delta low95 high95 wins',summary)


def summarize(src,out):
    for job in (screen,held,paths,times,trace,drift,repeat_energy):
        job(src,out)


def repeat_energy(src,out):
    values={}
    for arm in FINAL[:2]:
        a=np.array([np.loadtxt(src/f'readback/{arm}_{i}.csv',delimiter=',',skiprows=1) for i in range(8)])
        assert a.shape==(8,16,5) and np.all(a[:,:,0]==np.arange(16))
        assert np.isfinite(a).all()
        values[arm]=a[:,:,1:]
    x,y=values.values()
    assert np.array_equal(x[:,:,1],y[:,:,1])
    rows=[]
    for j,label in enumerate(['total','reciprocal','direct','rest']):
        for name,d in [('V13_repeat',x[::2]-x[1::2]),('V14_repeat',y[::2]-y[1::2]),('V14_minus_V13',y-x)]:
            u=d[:,:,j]
            rows.append([label,name,u.size,u.mean(),np.sqrt(np.mean(u*u)),abs(u).max()])
    write(out/'readback.csv','term comparison n mean rms max_abs',rows)
