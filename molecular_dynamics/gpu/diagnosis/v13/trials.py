"""Fresh processes for fixed Villin GPU screens, audits and paired comparisons."""
import csv
from pathlib import Path
import json
import os
import random
import subprocess
import sys
import time

from patch import SRC, BASE, ALPHAS, BOUNDS
import bench

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent/'results'
V12 = 'wg128-narrow-dual-wide-center-motion-rank-fp7-close'


def config(arm):
    name, _, layout = arm.partition('_')
    assert layout in ('', 'bin', 'hilbert', 'split')
    method, _, bound = name.partition('-')
    assert method in ('stock','V12','A','B','full','reuse')
    assert (bound in BOUNDS) if method in ('reuse','A','B') else not bound
    e = bench.env('stock' if arm=='stock' else V12)
    for k in ('V13_TAG','V13_BOUNDS','MD_UPLOAD','MD_REPORT'):
        e.pop(k,None)
    e.pop('V13_ORDER',None)
    if layout:
        e['V13_ORDER'] = layout
    if bound:
        e['V13_BOUNDS'] = bound
    if method in ('A','B','full'):
        i = int(method!='A')
        e['EW'] = 'q90_'+str(i)
        if bound:
            e['V13_TAG'] = '1'
        params = f'{ALPHAS[i]},54,50,45'
    else:
        params = f'{BASE},42,40,36'
    e['VARIANT'] = arm
    e['PYTHONPATH'] = str(Path.cwd())+os.pathsep+str(SRC)
    name = 'driver_'+arm.replace('-','_')
    e['DRIVER'] = name
    path = Path(name+'.py')
    source = (SRC/'run.py').read_text().replace('3.12341327434,42,40,36', params)
    assert 'setPMEParameters('+params+')' in source
    if not path.exists() or path.read_text()!=source:
        path.write_text(source)
    return e


def run(arm, tag, n, seed, mode=''):
    e = config(arm)
    if mode in ('list','post'):
        e['OPENMM_PLUGIN_DIR'] = str(Path(mode).resolve())
    if mode=='flags':
        e.update(TILES='1', FLAGS='1')
    if mode=='events':
        e.update(TILES='1',OPENMM_PLUGIN_DIR=str(Path('probe/plugin').resolve()))
    cmd=[sys.executable, e['DRIVER']+'.py', tag, str(seed), str(n), '250']
    with open(tag+'.log','x') as log:
        start=time.perf_counter()
        subprocess.run(cmd,env=e,check=True,stdout=log,stderr=log)
        elapsed=time.perf_counter()-start
    meta=json.loads(Path(tag+'.json').read_text())
    return elapsed,meta['loop_s'],meta['init_s']


def bench_rounds(stage, arms, steps, n, seed, plans=None):
    assert n%2==0 and len(arms)==len(set(arms))
    d = Path(stage)
    d.mkdir()
    rng = random.Random(seed)
    with open(stage+'.csv','x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('round order seed arm steps wall_s loop_s init_s'.split())
        for i in range(-1,n):
            if i<0:
                order = arms.copy()
            elif plans is not None:
                order = plans[i]
            elif i%2==0:
                order = rng.sample(arms,len(arms))
            else:
                order = order[::-1]
            for j,arm in enumerate(order):
                length=250 if i<0 else steps
                result=run(arm,str(d/f'r{i}_{arm}'),length,seed+101*i)
                w.writerow([i,j,seed+101*i,arm,length,*result])
                f.flush()
            print(stage, i, flush=True)


if __name__=='__main__':
    stage, steps, n, seed, *arms = sys.argv[1:]
    bench_rounds(stage,arms,int(steps),int(n),int(seed))
