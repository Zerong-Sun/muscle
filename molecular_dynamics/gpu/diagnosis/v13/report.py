"""V13 offline computations. Requires NumPy only. Never infer speed from concurrent runs."""
import csv
from pathlib import Path
import sys
import numpy as np
from confirm import MAIN, EXTRA, PROFILE, plans

ROOT = Path(__file__).resolve().parent.parent
OLD = ROOT/'results/v12'
SEEDS=(101,202,303,404,505)
ARMS=('V12_split','B-normal_split')
SETUPS={'screen': (4,2000,32501,9), 'layout': (4,2000,35001,7),
        'confirm': (10,5000,37133,5), 'extend': (6,10000,40071,3)}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, header, rows):
    with path.open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def stats(df,de,truth):
    rel=np.linalg.norm(df.reshape(len(df),-1),axis=1)/np.linalg.norm(truth.reshape(len(df),-1),axis=1)
    return (np.linalg.norm(df)/np.linalg.norm(truth), max(rel),abs(df).max(),
            de.mean(),de.std(),abs(de).max())


def frames(src,out):
    rows=[]
    refs=dict(np.load(src/'reference.npz'))
    arms=(*MAIN,*EXTRA,'A-normal','B-normal','full')
    data={arm:dict(np.load(src/f'frame_{arm}.npz')) for arm in arms}
    for arm in arms:
        f,e=data[arm]['F'],data[arm]['E']
        assert f.shape==(19,8867,3) and e.shape==(19,) and np.isfinite(f).all() and np.isfinite(e).all()
        for name,idx in [('previous',slice(0,9)),('other',slice(9,None))]:
            method='A' if arm.startswith('A') else ('B' if arm.startswith('B') or arm=='full' else 'base')
            for ref in ('tight',method, 'V12' if method=='base' else 'full'):
                if ref in data:
                    fr,er=data[ref]['F'][idx],data[ref]['E'][idx]
                else:
                    fr,er=refs[ref+'_F'][idx],refs[ref+'_E'][idx]
                m=stats(f[idx]-fr,e[idx]-er,fr)
                rows.append([name,arm,ref,len(fr),*m])
    write(out/'forces.csv','set arm reference frames relative_L2 worst_frame_L2 max_component mean_dU sd_dU max_abs_dU',rows)


def scans(src,out):
    rows=[]
    for arm in ('V12_split','A-normal','B-normal'):
        cut=1. if arm=='V12_split' else .9
        raw=read(src/f'scan_{arm}.csv')
        def trace(label):
            return np.array([[float(x[k]) for k in ('r_nm','energy_kJ_mol','force_kJ_mol_nm','net_kJ_mol_nm')]
                             for x in raw if x['sweep']==label])
        forward=trace('forward')
        reverse=trace('reverse')[::-1]
        assert forward.shape==reverse.shape==(1923,4)
        assert np.isfinite(forward).all() and np.isfinite(reverse).all()
        assert np.array_equal(forward[:,0],reverse[:,0])
        x,u,f,net=forward.T
        assert (net==0).all() and (reverse[:,3]==0).all()
        assert np.all(u[x>=cut]==0) and np.all(f[x>=cut]==0)
        assert np.all(u[x<cut]<0) and np.all(f[x<cut]>0)
        edge=np.searchsorted(x,cut)-1
        assert abs(x[edge]-(cut-2.**-20))<1e-12
        # Five-point derivative and composite Simpson, excluding the cutoff jump.
        h=2.**-11
        inside=(x<cut)&(x/h==np.floor(x/h))
        y,U,F=x[inside],u[inside],f[inside]
        assert np.all(np.diff(y)==h)
        end=(len(y)-1)//2*2
        work=h/3*(F[0]+F[end]+4*sum(F[1:end:2])+2*sum(F[2:end:2]))
        for d in (1,2,4,8):
            i=np.arange(2*d,len(y)-2*d)
            deriv=(U[i-2*d]-8*U[i-d]+8*U[i+d]-U[i+2*d])/(12*d*h)
            df=deriv-F[i]
            rows.append([arm,cut,d*h,len(i),np.linalg.norm(df)/np.linalg.norm(F[i]),abs(df).max(),
                         y[end],work-(U[end]-U[0]),max(abs(f-reverse[:,2])),max(abs(u-reverse[:,1])),
                         u[edge],f[edge]])
    write(out/'gradient.csv','arm cutoff_nm h_nm samples relative_L2 max_abs work_end_nm work_residual reverse_F reverse_U U_inside F_inside',rows)


def audit(src,out):
    rows=[]
    for arm in ('V12','V12_split','V12_hilbert','A-normal','B-normal','B-normal_split'):
        for seed in SEEDS[:3] if arm in ARMS else SEEDS[:2]:
            log=src/'audit'/f'{arm}_{seed}.log'
            checks=[[int(z) for z in line.split(',')[1:]] for line in log.read_text().splitlines()
                    if line.startswith('LIST,')]
            expected = [251,252,300,502,755,1000] if seed==303 else [0,4,9,30,101,250]
            assert [x[0] for x in checks]==expected
            for line in checks:
                assert line[-3:]==[0,0,0] and line[2]==468 and line[4]-line[5]==11469
                rows.append([arm,seed,*line])
    write(out/'tiles.csv','arm seed call tiles exclusion_tiles sentinels in_radius valid_pairs missed duplicate duplicate_slots',rows)


def drift(src,out):
    rows=[]
    for seed in SEEDS:
        runs=[('V12',OLD/f'confirm_close_{seed}.csv')]+[(a,src/f'long_{a}_{seed}.csv') for a in ARMS]
        for arm,path in runs:
            tr=read(path)
            assert len(tr)==2001
            if arm=='V12':
                digest=tr[0]['xv_sha256']
            assert tr[0]['xv_sha256']==digest
            ts,E,c,k,d=[np.array([float(r[f]) for r in tr]) for f in
                        ('ps','total_kJ_mol','max_constraint_nm','Kcm_kJ_mol','displacement_nm')]
            assert np.array_equal(ts,np.arange(2001)*.5) and np.isfinite(E+c+k+d).all()
            for start in (0,100,500):
                j=ts>=start
                t=ts[j]/1000
                slope,b=np.polyfit(t,E[j],1)
                rows.append([arm,seed,start,slope,abs(slope),np.std(E[j]-slope*t-b),
                             max(c[j]),max(k[j]),max(d[j])])
    write(out/'drift.csv','arm seed start_ps slope abs_slope detrended_rms max_constraint_nm peak_Kcm max_displacement_nm',rows)
    means=[]
    for start in (0,100,500):
        for arm in ['V12',*ARMS]:
            r=np.array([x[3:] for x in rows if x[0]==arm and x[2]==start])
            if arm=='V12':
                control=r
            means.append([arm,start,len(r),*r[:,:3].mean(axis=0),max(r[:,3]),sum(r[:,1]<control[:,1])])
    write(out/'means.csv','arm start_ps seeds signed_slope mean_abs_slope detrended_rms max_constraint_nm wins_vs_V12',means)
    # Enumerate all n^n bootstrap index vectors for five paired seeds.
    from itertools import product
    resamples=np.array(list(product(range(len(SEEDS)),repeat=len(SEEDS))))
    pairs=[]
    for start in (0,100,500):
        for arm in ('V12',*ARMS):
            slopes=np.array([x[4] for x in rows if x[0]==arm and x[2]==start])
            if arm=='V12':
                base=slopes
                continue
            changes=slopes-base
            lo,hi=np.percentile(changes[resamples].mean(axis=1),[2.5,97.5])
            pairs.append([arm,start,len(SEEDS),changes.mean(),100*changes.mean()/base.mean(),lo,hi])
    write(out/'drift_change.csv','arm start_ps seeds mean_abs_delta pct paired_low95 paired_high95',pairs)


def timing(src,out,stages=SETUPS):
    rows=[]
    rng=np.random.default_rng(13013)
    for stage in stages:
        n,steps,seed,count=SETUPS[stage]
        table=read(src/(stage+'.csv'))
        assert len(table)==count*(n+1)
        groups={}
        for row in table:
            arm=row['arm']
            i=int(row['round'])
            assert int(row['seed'])==seed+101*i and int(row['steps'])==(250 if i<0 else steps)
            assert 0<float(row['loop_s'])<float(row['wall_s'])
            assert arm not in groups.setdefault(i,{}) and int(row['order'])==len(groups[i])
            groups[i][arm]=row
        assert set(groups)==set(range(-1,n)) and len(groups[-1])==count
        arms=list(groups[-1])
        orders=[list(groups[i]) for i in range(n)]
        assert all(set(row)==set(arms) for row in orders)
        if stage in ('confirm','extend'):
            assert orders==plans(MAIN+EXTRA if stage=='confirm' else MAIN)
        else:
            assert all(orders[i]==orders[i+1][::-1] for i in range(0,n,2))
        idx=rng.integers(n,size=(20000,n))
        for control in ['V12','stock','V12_hilbert','V12_split']:
            if control not in arms:
                continue
            for arm in arms:
                if control == arm or (control not in ('V12','stock') and arm not in ARMS):
                    continue
                for metric in ['wall_s','loop_s']:
                    a,b=[np.array([float(groups[i][k][metric]) for i in range(n)]) for k in (control,arm)]
                    delta=100*(b/a-1)
                    lo,hi=np.percentile(np.median(delta[idx],axis=1),[2.5,97.5])
                    rows.append([stage,control,arm,metric,n,np.median(a),np.median(b),np.median(delta),
                                 lo,hi,sum(b<a),min(delta),max(delta)])
    write(out/'timing.csv','stage baseline arm metric n base_s test_s paired_median_pct low95 high95 wins min_pct max_pct',rows)


def summarize(src,out):
    frames(src,out)
    scans(src,out)
    audit(src,out)
    drift(src,out)
    timing(src,out)


if __name__=='__main__':
    summarize(Path(sys.argv[1]),Path(sys.argv[2]))
