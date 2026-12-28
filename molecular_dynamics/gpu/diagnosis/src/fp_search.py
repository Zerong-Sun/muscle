"""V9: rank coefficient sets by actual GPU outputs, before running any MD candidate."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
from numpy.polynomial.polynomial import polyval
from fit_joint import ALPHA, DEFAULT, LN, derivative, fit, targets, reference

HERE=Path(__file__).resolve().parent
OLD=json.loads(DEFAULT.read_text())['joint7']
# Normalizers are fixed engineering scales, not fitted using trajectories.
FIELDS='rms_U rms_S rms_Sgpu_minus_D rms_S_minus_D rms_U_cont rms_S_cont max_U max_S'.split()
SCALE=np.array([3e-8,5.5e-8,5.5e-8,1e-8,4e-9,1.5e-8,2.5e-7,3e-7])
WEIGHT=np.array([1.,2.,1.,.20,.03,.06,.05,.08])


def encode(f,k=0.,order=0):
    # c = A,B,k,order,P0..P7,Q0..Q10,unused. Match the OpenCL buffer layout.
    return np.float32([*f['logs'],k,order,*(np.exp2(-k)*np.array(f['p']+f['q'])),0.])


def analytic(c,r):
    a,b=c[:2].astype(float)*LN
    g=np.exp2(float(c[2])-r*(float(c[0])+float(c[1])*r))
    p,q=c[4:12].astype(float),c[12:23].astype(float)
    return g*polyval(r,q),g*polyval(r,p),g*polyval(r,derivative(q,a,b))


def grid(x):
    # The second half refers to sqrt(binary32(x*x)), before device rsqrt rounding.
    x=np.asarray(x,dtype='f')
    r=np.r_[x.astype(float),np.sqrt((x*x).astype(float))]
    return x,r,np.fromiter(map(math.erfc,r*ALPHA),float),reference(r)


def measure(c,data,outputs):
    x,r,u,s=data
    v,p,d=analytic(c,r)
    ug,sg=outputs.T
    eu,es=ug-u,sg-s
    def rms(y):
        return np.sqrt(np.mean(y*y))
    m=np.array([rms(y) for y in (eu,es,sg-d,p-d,v-u,p-s)]+[np.max(abs(eu)),np.max(abs(es))])
    score=np.sqrt(np.average((m/SCALE)**2,weights=WEIGHT))
    return score,m


class Device:
    def __init__(self, source=HERE/"rounding.cl"):
        self.source=source

    def __enter__(self):
        self.p=subprocess.Popen(["./rounding",self.source],stdin=subprocess.PIPE,
                                stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        assert self.p.stderr.readline().strip()==b'Apple M2 Pro'
        return self

    def evaluate(self,c,x):
        stream=self.p.stdin
        stream.write(np.uint32([len(x),len(c)]).tobytes())
        stream.write(np.float32(x).tobytes())
        stream.write(np.float32(c).tobytes())
        stream.flush()
        buf=self.p.stdout.read(16*len(x)*len(c))
        if len(buf)!=16*len(x)*len(c):
            raise RuntimeError(self.p.stderr.read().decode()[:1000])
        v=np.frombuffer(buf,'f').reshape(len(c),2*len(x),2)
        assert np.isfinite(v).all() and v.min()>0.
        return v

    def __exit__(self,*exc):
        self.p.stdin.close()
        assert self.p.wait()==0


def search():
    data=grid((np.arange(8192)+.5)/8192)
    coeff,log,seen=[],[],set()
    with Device() as gpu:
        def test(stage,params):
            new=[]
            for c in params:
                key=c.tobytes()
                if key not in seen:
                    seen.add(key)
                    new.append(c)
            for i in range(0,len(new),64):
                batch=new[i:i+64]
                for c,result in zip(batch,gpu.evaluate(batch,data[0])):
                    score,m=measure(c,data,result)
                    log.append([len(coeff),stage,score,*m,hashlib.sha256(result.tobytes()).hexdigest()])
                    coeff.append(c)
            best=min(log,key=lambda x:x[2])
            print(stage,len(coeff),best[:5],flush=True)

        def top(n):
            return [coeff[row[0]] for row in sorted(log,key=lambda x:x[2])[:n]]

        test('baseline',[encode(OLD)])
        test('shift',[encode(OLD,k,o) for o in (0,1) for k in np.arange(-32,161)/64])
        # Keep diverse offsets before revisiting the shape of the exponential.
        shifts=[]
        for c in top(len(log)):
            if all(c[3]!=o or abs(c[2]-k)>.10 for k,o in shifts):
                shifts.append((float(c[2]),int(c[3])))
            if len(shifts)==6:
                break
        shapes=[]
        for i in range(-5,6):
            for j in range(-5,6):
                shapes.append(fit(targets(512),7,3.81637+i*.001,8.95258+j*.0004))
        test('refit',[encode(f,k,o) for f in shapes for k,o in shifts])
        # Perturb stored coefficients by integer ULPs. Leave P0 and Q0 tied.
        for step in (4,2,1,1):
            candidates=[]
            for c in top(6):
                for idx in [0,1,*range(5,12),*range(13,23)]:
                    for sign in (-1,1):
                        v=c.copy()
                        v[idx]+=np.float32(sign*step)*np.spacing(c[idx])
                        candidates.append(v)
            test('ulp'+str(step),candidates)
        winner=top(1)[0]
        assert len(winner)==24 and winner[4]==winner[12]
    with open('search.csv','x') as f:
        w=csv.writer(f)
        w.writerow(['id','stage','score',*FIELDS,'output_sha256'])
        w.writerows(log)
    np.save('candidates.npy',np.stack(coeff))
    with open('fp7.json','x') as f:
        print(json.dumps(winner.tolist(),indent=2),file=f)


if __name__=='__main__':
    search()
