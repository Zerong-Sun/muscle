"""Independent GPU replay with literal coefficients and two forms of the distance."""
from pathlib import Path
import csv
import hashlib
import json
import subprocess
import sys

import numpy as np

from fp_search import Device, FIELDS, HERE, grid, measure
from fit_joint import factors
from split_report import read
sys.path.insert(0,str(HERE.parents[1]/'src'))
import finite
import joint

LABELS=['V2','V8','shift','refit','V9']


def finalists(root):
    rows=read(root/'search.csv')
    ids=[min((r for r in rows if r['stage']==stage),key=lambda r:float(r['score']))['id']
         for stage in ['baseline','shift','refit']]
    ids.append(min(rows,key=lambda r:float(r['score']))['id'])
    return {label:int(i) for label,i in zip(LABELS[1:],ids)}


def report_holdout(root,out):
    ids=finalists(root)
    coeff=np.load(root/'candidates.npy')
    with np.load(root/'holdout.npz') as archive, (out/'holdout.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow(['mode','id','path','n',*FIELDS,'different','max_replay_diff'])
        x=archive['distance']
        data=grid(x)
        for name in LABELS:
            v=archive[name]
            assert v.shape==(2*len(x),2) and np.isfinite(v).all() and v.min()>0
            for path,ix in [('direct',slice(0,len(x))),('rsqrt',slice(len(x),None))]:
                r,u,s=(a[ix] for a in data[1:])
                if name=='V2':
                    a,b,d=factors(None,r)
                    ug,sg=v[ix].T
                    m=[np.sqrt(np.mean(y*y)) for y in (ug-u,sg-s,sg-d,b-d,a-u,b-s)]
                    m+=[max(abs(ug-u)),max(abs(sg-s))]
                    extra=['','']
                else:
                    _,m=measure(coeff[ids[name]],(x,r,u,s),v[ix])
                    delta=v[ix]-archive['search_'+name][ix]
                    extra=[np.count_nonzero(delta),abs(delta).max()]
                w.writerow([name,ids.get(name,''),path,len(x),*m,*extra])


def main():
    root=Path('.')
    ids=finalists(root)
    c=np.load('candidates.npy')
    assert np.array_equal(c[ids['V9']],json.loads(Path('fp7.json').read_text()))
    bodies={'V2':Path('trial/gen/dual.cl').read_text().split('#endif\n\n',1)[1].split('    real tempForce')[0],
            'V8':joint.formula('even7')}
    for name in ('shift','refit','V9'):
        bodies[name]=finite.formula(c[ids[name]])
    assert bodies['V9']==finite.formula()
    assert bodies['V9'] in Path('trial/gen/fp7.cl').read_text()
    assert bodies['V8'] in Path('trial/gen/even7.cl').read_text()
    # Random nonzero binary32 distances; remove all values in the training grid.
    rng=np.random.default_rng(913321)
    points=rng.choice(2**24-1,70000,replace=False)+1
    x=np.float32(points[points%2048!=1024][:65536]*2.**-24)
    assert len(x)==65536
    store={'distance':x}
    template=(HERE/'rounding.cl').read_text()
    with Device() as gpu:
        dynamic=gpu.evaluate([c[i] for i in ids.values()],x)
        for name,row in zip(ids,dynamic):
            store['search_'+name]=row
    for name,body in bodies.items():
        p=Path('literal_'+name+'.cl')
        code='#define INCLUDE_ENERGY 1\n'+template.split('    float el=')[0]+body+'''
    result[k*n+i]=(float2)(erfcAlphaR,factor);
}
'''
        p.write_text(code)
        with Device(p) as gpu:
            store[name]=gpu.evaluate([c[0]],x)[0]
    np.savez_compressed('holdout.npz',**store)
    report_holdout(root,root)
    # Repeat the V8 2^23-point grid in the original isolated kernel.
    subprocess.run(['clang++','-std=c++17','-O2',HERE/'screen_factors.cpp','-framework','OpenCL','-o','screen'],check=True)
    with open('dense.csv','x') as f:
        w=csv.writer(f)
        w.writerow('mode gpu n rms_U max_U rms_S max_S output_sha256'.split())
        for name in ('V2','V8','V9'):
            p=Path('dense_'+name+'.cl')
            p.write_text('''#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
'''+bodies[name]+'''
    result[i] = (float2)(erfcAlphaR,factor);
}
''')
            run=subprocess.run(['./screen',p],capture_output=True,check=True)
            assert run.stderr.decode().strip()=='Apple M2 Pro'
            v=np.frombuffer(run.stdout,'f').reshape(-1,2)
            n=1<<23
            assert len(v)==n and np.isfinite(v).all() and v.min()>0
            sse,worst=np.zeros(2),np.zeros(2)
            from fit_joint import ALPHA, reference
            from math import erfc
            for i in range(0,n,1<<18):
                r=(np.arange(i,i+(1<<18))+.5)/n
                u=np.fromiter(map(erfc,r*ALPHA),float)
                error=v[i:i+len(r)]-np.column_stack([u,reference(r)])
                sse+=(error*error).sum(axis=0)
                worst=np.maximum(worst,np.max(abs(error),axis=0))
            w.writerow([name,'Apple M2 Pro',n,*np.column_stack([np.sqrt(sse/n),worst]).ravel(),
                        hashlib.sha256(run.stdout).hexdigest()])
            f.flush()


if __name__=='__main__':
    main()
