"""Check rigid water extrapolation on the fixed Villin windows, without using future coordinates to fit it."""
import csv
from pathlib import Path

import numpy as np

def image(x,box):
    return x-np.rint(x/box)*box

def norm(x):
    return np.linalg.norm(x,axis=-1)

def predict(initial,v,box):
    # Device water order is O H H. Confirm geometry and parameters before use.
    x=initial[584:].reshape(-1,3,4)
    vel=v[584:].reshape(-1,3,4)
    assert np.allclose(x[:,:,3],[-.834,.417,.417])
    assert np.allclose(vel[:,:,3],1/np.array([16,1.008,1.008]))
    p=image(x[:,:,:3]-x[:,:1,:3],box)
    assert np.allclose(norm(p[:,1:]),.09572,atol=1e-6)
    mass=1/vel[:,:,3,None]
    def mean(a):
        return (a*mass).sum(axis=1,keepdims=True)/mass.sum(axis=1,keepdims=True)
    r=p-mean(p)
    u=vel[:,:,:3]
    com=mean(u)
    # Solve I omega = angular momentum for the least-squares rigid velocity.
    moment=(mass*np.cross(r,u-com)).sum(axis=1)
    tensor=r.transpose(0,2,1)@(r*mass)
    inertia=np.eye(3)*np.trace(tensor,axis1=1,axis2=2)[:,None,None]-tensor
    omega=np.linalg.solve(inertia,moment[...,None]).transpose(0,2,1)
    def at(t):
        angle=t*norm(omega)[...,None]
        w=np.cross(omega,r)
        rotation=t*np.sinc(angle/np.pi)*w+.5*t*t*np.sinc(angle/(2*np.pi))**2*np.cross(omega,w)
        return {'static':np.zeros_like(r),'linear':.004*u,
                'rigid':t*com+rotation,'ballistic':t*u}
    return at

def read(path):
    return np.fromfile(path,'<f4',8867*4,offset=24).reshape(-1,4).astype(float)

with open('rigid.csv','w') as out:
    w=csv.writer(out)
    w.writerow('seed start age predictor H_max_nm H_rms_nm H_outside_027 O_max_nm O_rms_nm O_outside_009'.split())
    for row in csv.DictReader(open('windows.csv')):
        seed,start,n=[int(row[k]) for k in ['seed','start','steps']]
        directory=Path('diagnosis')/f'windows_{seed}'
        def frame(step):
            return directory/f'{step+int(step>0)}.bin'
        base=frame(start)
        box=np.fromfile(base,'<f4',3,offset=12).astype(float)
        x=read(base)
        v=np.fromfile(base.with_suffix('.vel'),'<f4').reshape(-1,4).astype(float)
        model=predict(x,v,box)
        centers=model(.004)
        for age in range(n):
            moved=image((read(frame(start+age))-x)[584:,:3],box).reshape(-1,3,3)
            now=model(.002*age)
            for name,shift in [('static',centers['static']),('linear',centers['linear']),
                               ('rotated',centers['rigid']),('ballistic',now['ballistic']),('rigid',now['rigid'])]:
                d=norm(moved-shift)
                def stats(a,r):
                    return a.max(),np.mean(a*a)**.5,(a>r).sum()
                w.writerow([seed,start,age,name,*stats(d[:,1:],.027),*stats(d[:,0],.009)])
