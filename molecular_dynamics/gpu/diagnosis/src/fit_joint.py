"""V8: constrained least squares for Gaussian-scaled Ewald factors."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial import polynomial as poly
from radial_scan import ALPHA, TABLE, reference, unpack

LN = math.log(2.)
DEFAULT = TABLE.with_name('joint.json')


def targets(n):
    r = (np.arange(n)+0.5)/n
    return r, np.array(list(map(math.erfc, ALPHA*r))), reference(r)


def derivative(q, a, b):
    p = poly.polymul(q, [1.,a,2*b])
    p[1:len(q)] -= np.arange(1,len(q))*q[1:]
    return p


def fit(grid, degree, a, b, potential=10):
    r,u,s = grid
    logs = np.float32(np.array([a,b])/LN).astype(float)
    a,b = logs*LN
    m = np.exp(-r*(a+b*r))[:,None]*poly.polyvander(r,potential)
    d = m*((1+r*(a+2*b*r))[:,None]-np.arange(potential+1))
    # U=G Q, S=G P. Fix Q(0)=P(0)=1, P'(0)=a so S'(0)=0.
    # Optimize U, S, the force derived from U, and their discrepancy.
    mp = m[:,2:degree+1]
    f0 = m[:,0]+a*m[:,1]
    zero = np.zeros_like(mp)
    zq = np.zeros_like(m[:,1:])
    A = np.block([[m[:,1:],zero],[zq,mp],[d[:,1:],zero],[d[:,1:],-mp]])
    y = np.concatenate([u-m[:,0],s-f0,s-d[:,0],f0-d[:,0]])
    c = np.linalg.lstsq(A,y,rcond=None)[0]
    q = np.float32(np.r_[1.,c[:potential]]).astype(float)
    p = np.float32(np.r_[1.,a,c[potential:]]).astype(float)
    return dict(logs=logs.tolist(),q=q.tolist(),p=p.tolist())


def derived(f):
    a,b = np.array(f['logs'])*LN
    return dict(f,p=np.float32(derivative(f['q'],a,b)).astype(float).tolist())


def factors(f,r):
    if f is None:
        table=json.loads(TABLE.read_text())
        c,k,p=unpack(table,'dual_scale',6)
        _,_,q=unpack(table,'hybrid_potential',7)
        z=r-c+k*r*r
        u=q(z)**2
        return u,p(z)**2,u-2*r*q(z)*q.deriv()(z)*(1+2*k*r)
    a,b=np.array(f['logs'])*LN
    g=np.exp(-r*(a+b*r))
    return tuple(g*poly.polyval(r,c) for c in (f['q'],f['p'],derivative(f['q'],a,b)))


def metrics(f,grid):
    r,u,s=grid
    v,p,d=factors(f,r)
    return [x for e in (v-u,p-s,d-s,p-d) for x in (np.sqrt(np.mean(e**2)),max(abs(e)))]


def search():
    # The exploratory search used a broad grid and then a local refinement.
    # Freeze neighborhoods so that the final joint search is deterministic.
    train=targets(512)
    selected={}
    logs=[]
    for degree,a0,b0 in [(5,2.8263,8.831),(6,4.035,9.184),(7,3.80973,8.95098),(8,3.59913,8.63070)]:
        best=float('inf')
        for step in (.002,.0002,.00002):
            for i in range(-3,4):
                for j in range(-3,4):
                    f=fit(train,degree,a0+i*step,b0+j*step)
                    v=metrics(f,train)
                    score=np.linalg.norm(v[::2])+0.05*np.linalg.norm(v[1::2])
                    logs.append([degree,step,*f['logs'],score,*v])
                    if score<best:
                        best=score
                        selected['joint'+str(degree)]=f
            a0,b0=np.array(selected['joint'+str(degree)]['logs'])*LN
    selected['grad12']=derived(selected['joint7'])
    selected['grad7']=derived(fit(train,5,3.81,8.95,5))
    return selected,logs


COLUMNS='rms_U max_U rms_S max_S rms_derived max_derived rms_gap max_gap'.split()


def evaluate(fits,path):
    grid=targets(131072)
    with path.open('x') as out:
        w=csv.writer(out)
        w.writerow(['variant',*COLUMNS])
        for name,f in [('V2',None),*fits.items()]:
            w.writerow([name,*metrics(f,grid)])


if __name__=='__main__':
    fits,logs=search()
    with open('joint.json','x') as out:
        print(json.dumps(fits,indent=2),file=out)
    with open('search.csv','x') as out:
        w=csv.writer(out)
        w.writerow(['degree','step','log_a','log_b','score',*COLUMNS])
        w.writerows(logs)
    evaluate(fits,Path('analytic.csv'))
