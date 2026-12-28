"""Resolve the rigid-water impulse into three edge components and measure work."""
import csv
import os
import subprocess
import sys
import numpy as np
from work_precision import DT, PILOT, COUNT, FIELDS, product, env, variant


def resolve(r,j):
    # J1 = (l1+l3)*u-l3*v, J2 = (l2+l3)*v-l3*u.
    u,v=r[:,0],r[:,1]
    uu,uv,vv=product(u,u),product(u,v),product(v,v)
    inv=1/(uu*vv-uv*uv)
    j1,j2=j[:,1],j[:,2]
    a,b,c,d=product(j1,u),product(j1,v),product(j2,u),product(j2,v)
    l3=.5*((a+d)*uv-b*uu-c*vv)*inv
    return np.stack(((a*vv-b*uv)*inv-l3,(d*uu-c*uv)*inv-l3,l3),axis=1)


def run(arm):
    from run import context
    a,b,d=np.loadtxt('constraints.csv',delimiter=',',skiprows=1,unpack=True)
    ix=a>=584
    a,b=a[ix].astype(int),b[ix].astype(int)
    d=d[ix].reshape(-1,3)
    assert np.all(a.reshape(-1,3)==np.arange(584,8867,3)[:,None]+[0,0,1])
    assert np.all(b.reshape(-1,3)==np.arange(584,8867,3)[:,None]+[1,2,2])
    m=np.loadtxt('mass.csv',delimiter=',',skiprows=1)[584:,1].reshape(-1,3,1)
    with open('water_'+arm+'.csv','x') as out:
        w=csv.writer(out)
        w.writerow((FIELDS+' force_gap slip remainder rms_gap_nm').split())
        for seed in PILOT:
            c,integ,_=context()
            with np.load(f'initial_{seed}.npz') as init:
                c.setPositions(init['x'])
                c.setVelocities(init['v'])
            os.environ['MD_REPORT']='1'
            for step in range(COUNT+2):
                if step:
                    integ.step(1)
                st=c.getState(positions=True,velocities=True,forces=True)
                x=st.getPositions(asNumpy=True)._value
                v,f=[fn(asNumpy=True)._value[584:].reshape(-1,3,3) for fn in
                     (st.getVelocities,st.getForces)]
                r=(x[b]-x[a]).reshape(-1,3,3)
                sq=product(r,r)
                if step>=2:
                    impulse=m*(v-prevv)-DT*prevf
                    mult=resolve(old,impulse)
                    work=(impulse*(v+prevv)).sum()*.5
                    length=(mult*(sq-older_sq)).sum()/(4*DT)
                    chord=(mult*(product(old-older,old-older)-product(r-old,r-old))).sum()/(4*DT)
                    err=(np.sqrt(old_sq)-d)*1e3
                    gap=DT*.5*(v+prevv)-.5*(x[584:].reshape(-1,3,3)-older_x)
                    force_gap=(prevf*gap).sum()
                    slip=(m*(v-prevv)*gap).sum()/DT
                    remainder=work-length-chord+force_gap-slip
                    w.writerow([seed,step-1,np.sqrt(np.mean(err**2)),abs(err).max(),
                                work,length,chord,work-length-chord,force_gap,slip,remainder,np.sqrt(np.mean(gap**2))])
                if step:
                    older,older_sq,older_x=old,old_sq,old_x
                old,old_sq,prevv,prevf,old_x=r,sq,v,f,x[584:].reshape(-1,3,3)
            del os.environ['MD_REPORT']
            del c,integ
            out.flush()
            print(arm,seed,flush=True)


if __name__=='__main__':
    if sys.argv[1]=='one':
        run(sys.argv[2])
    else:
        for arm in sys.argv[1:]:
            subprocess.run([sys.executable,__file__,'one',arm],env=env(variant(arm)),check=True)
