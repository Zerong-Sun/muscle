"""Same generated OpenCL expressions on a uniform binary32 grid, no integration."""
import csv
import hashlib
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from fit_joint import ALPHA
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'src'))
from joint import MODES, formula

N=1<<23


def screen():
    subprocess.run(['clang++','-std=c++17','-O2',Path(__file__).with_name('screen_factors.cpp'),
                    '-framework','OpenCL','-o','screen'],check=True)
    with open('device.csv','x') as out:
        w=csv.writer(out)
        w.writerow('variant gpu n rms_U max_U rms_S max_S min_U min_S hash'.split())
        for mode in ('dual','joint5','joint6',*MODES,'grad7'):
            if mode=='dual':
                source=Path('gen/dual.cl').read_text().split('#endif\n\n',1)[1].split('    real tempForce')[0]
            else:
                source=formula(mode)
                if mode in MODES:
                    assert source in Path('gen/'+mode+'.cl').read_text()
            code='''#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
'''+source+'''
    result[i] = (float2)(erfcAlphaR,factor);
}
'''
            p=Path('screen_'+mode+'.cl')
            p.write_text(code)
            run=subprocess.run(['./screen',p],capture_output=True)
            if run.returncode:
                raise RuntimeError(run.stderr.decode()[-700:])
            name=run.stderr.decode().strip()
            assert name=='Apple M2 Pro'
            data=np.frombuffer(run.stdout,dtype=np.float32).reshape(N,2)
            assert np.isfinite(data).all()
            sse=np.zeros(2)
            worst=np.zeros(2)
            for i in range(0,N,1<<18):
                v=data[i:i+(1<<18)]
                x=ALPHA*(i+np.arange(len(v))+.5)/N
                u=np.fromiter(map(math.erfc,x),float,count=len(x))
                s=u+2/math.sqrt(math.pi)*x*np.exp(-x*x)
                err=v-np.column_stack((u,s))
                sse+=(err*err).sum(axis=0)
                worst=np.maximum(worst,np.abs(err).max(axis=0))
            w.writerow([mode,name,N,*np.column_stack((np.sqrt(sse/N),worst)).ravel(),
                        *data.min(axis=0),hashlib.sha256(run.stdout).hexdigest()])
            out.flush()


if __name__=='__main__':
    screen()
