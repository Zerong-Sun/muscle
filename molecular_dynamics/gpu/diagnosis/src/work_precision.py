"""Isolate the work term from imperfect bond lengths on actual GPU trajectories."""
import csv
import os
import sys
import subprocess
import numpy as np

from trace_origin import env,variant,PILOT

COUNT=4096
DT=float(np.float32(.002))
FIELDS='seed step rms_pm max_pm impulse_work length_work chord_work other_work'


def product(x,y):
    return (x*y).sum(axis=-1)


def run(arm):
    from run import context
    a,b,d=np.loadtxt('constraints.csv',delimiter=',',skiprows=1,unpack=True)
    pairs=a<584
    a,b,d=a[pairs].astype(int),b[pairs].astype(int),d[pairs]
    m=np.loadtxt('mass.csv',delimiter=',',skiprows=1)[:,1]
    assert len(set(b))==len(a)==293 and not set(a)&set(b) and np.all(m[b]<2)
    with open('work_'+arm+'.csv','x') as out:
        w=csv.writer(out)
        w.writerow(FIELDS.split())
        for seed in PILOT:
            c,integ,_=context()
            with np.load(f'initial_{seed}.npz') as init:
                c.setPositions(init['x'])
                c.setVelocities(init['v'])
            # Read main+low in double on the host, without changing device positions.
            os.environ['MD_REPORT']='1'
            for step in range(COUNT+2):
                if step:
                    integ.step(1)
                st=c.getState(positions=True,velocities=True,forces=True)
                x,v,f=[fn(asNumpy=True)._value[:584] for fn in
                       (st.getPositions,st.getVelocities,st.getForces)]
                r=x[b]-x[a]
                sq=product(r,r)
                if step>=2:
                    # At time n=step-1 use the two neighbouring half velocities.
                    # The work from removing uniform velocity cancels in a relative
                    # velocity, but would contaminate the inferred multiplier.
                    impulse=m[b,None]*(v[b]-prevv[b])-DT*prevf[b]
                    mult=product(impulse,old)/old_sq
                    dv=(v[b]-v[a]+prevv[b]-prevv[a])*.5
                    work=product(impulse,dv).sum()
                    length=mult@(sq-older_sq)/(4*DT)
                    chord=mult@(product(old-older,old-older)-product(r-old,r-old))/(4*DT)
                    err=(np.sqrt(old_sq)-d)*1e3
                    w.writerow([seed,step-1,np.sqrt(np.mean(err**2)),max(abs(err)),
                                work,length,chord,work-length-chord])
                if step:
                    older,older_sq=old,old_sq
                old,old_sq,prevv,prevf=r,sq,v,f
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
