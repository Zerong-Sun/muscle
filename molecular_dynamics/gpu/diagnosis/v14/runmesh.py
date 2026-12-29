"""Fixed V13 system. One fresh interpreter per variant and trial."""
import csv
from hashlib import sha256
import importlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from model import ROOT,ARCH,OPTIONS,FLAGS,BASE,SEEDS,PILOT,FAST
sys.path.insert(1,str(ROOT/'v13'))
import trials
from preflight import signatures


def config(arm,probe=False):
    order,x,y,z=OPTIONS[arm]
    e=trials.config('V12_split')
    for k in list(e):
        if k.startswith('V14_'):
            e.pop(k)
    if arm!='V13':
        e['V14_ORDER']=str(order)
        for bit,flag in zip(FLAGS[arm],['DIRECT','SPLIT','SITE']):
            if bit=='1':
                e['V14_'+flag]='1'
    e['VARIANT']=arm
    e['OPENMM_PLUGIN_DIR']=str((Path('probe' if probe else '.')/('plugin' if arm=='V13' else 'v14plugin')).resolve())
    if arm in FAST:
        e['OPENMM_PLUGIN_DIR']=str(Path(e['OPENMM_PLUGIN_DIR']).with_name('fastplugin'))
        fast,sparse,period=FAST[arm]
        for flag,value in [('FAST',fast),('SPARSE',sparse),('PERIOD',period)]:
            if value:
                e['V14_'+flag]=str(value)
    src=Path(e['DRIVER']+'.py').read_text()
    assert src.count(',42,40,36)')==1
    e['DRIVER']=f'driver_{x}_{y}_{z}'
    path=Path(e['DRIVER']+'.py')
    code=src.replace(',42,40,36)',f',{x},{y},{z})')
    if not path.exists():
        path.write_text(code)
    assert path.read_text()==code
    return e


def verify(log,arm):
    lines=[x.split() for x in log.read_text().splitlines() if x.startswith('V14 ')]
    if arm=='V13':
        assert not lines
    else:
        assert len(lines)==1 and tuple(map(int,lines[0][1:5]))==OPTIONS[arm],(arm,lines)
        assert lines[0][6]==FLAGS[arm] and 0<float(lines[0][5])<60000
        if arm in FAST:
            a,b,t=FAST[arm]
            assert lines[0][7:]==[f'{a}{b}',str(t or 4)]


def launch(arm,tag,*args,mode=''):
    e=config(arm,mode=='events')
    if mode in ('events','flags'):
        e['TILES']='1'
        if mode=='flags':
            e['FLAGS']='1'
    if mode in ('','events','flags'):
        cmd=[sys.executable,e['DRIVER']+'.py',tag,*map(str,args),'250']
    else:
        cmd=[sys.executable,__file__,mode,arm,tag,*map(str,args)]
    log=Path(tag+'.log')
    with log.open('x') as f:
        start=time.perf_counter()
        subprocess.run(cmd,env=e,stdout=f,stderr=f,check=True)
        wall=time.perf_counter()-start
    verify(log,arm)
    return wall


def frames(tag):
    from truth import positions
    ctx,integ,props=driver.context(split=True)
    values=[]
    for pos in positions()[:9]:
        ctx.setPositions(pos)
        st=ctx.getState(forces=True,energy=True)
        q=ctx.getState(forces=True,energy=True,groups=4)
        values.append((st.getForces(asNumpy=True)._value,st.getPotentialEnergy()._value,
                       q.getForces(asNumpy=True)._value,q.getPotentialEnergy()._value))
    with open(tag+'.npz','xb') as f:
        np.savez_compressed(f,**dict(zip(('F','E','R','U'),map(np.array,zip(*values)))))


def ready():
    v13=ARCH/'v13'
    hashes={name:digest for digest,name in (s.split() for s in (v13/'build.sha256').read_text().splitlines())}
    assert sha256(Path('v13.cpp').read_bytes()).hexdigest()==hashes['gen/CommonCalcNonbondedForce.cpp']
    for d in ('plugin','probe/plugin','v14plugin','probe/v14plugin'):
        path=Path(d)/'libOpenMMOpenCL.dylib'
        h=signatures(ARCH/'v12',path,Path('gen'))
        if 'v14' not in d:
            assert h==hashes[str(path)]
        else:
            assert b'V14_ORDER' in path.read_bytes()
        print(h,path,flush=True)
    for arm in ['V13','copy','direct','both']:
        launch(arm,'pre_'+arm,101,5,mode='long')
        with open('pre_'+arm+'_'+arm+'_101.csv') as a,(v13/'long_V12_split_101.csv').open() as b:
            cur=list(csv.DictReader(a))
            expected=list(csv.DictReader(b))[:11]
            assert len(cur)==11 and [r['xv_sha256'] for r in cur]==[r['xv_sha256'] for r in expected],arm
        print(arm,'11 states reproduced',flush=True)


if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='ready':
        ready()
    elif mode in ('screen','second'):
        Path('sample').mkdir(exist_ok=True)
        with np.load(ARCH/'v13/reference.npz') as ref:
            force=ref['tight_F'][:9]
            energy=ref['tight_E'][:9]
        for arm in (PILOT if mode=='screen' else FAST):
            tag='sample/'+arm
            if not Path(tag+'.npz').exists():
                launch(arm,tag,mode='frames')
            with np.load(tag+'.npz') as data:
                df=data['F']-force
                du=data['E']-energy
                print(arm,np.linalg.norm(df)/np.linalg.norm(force),abs(df).max(),np.std(du),abs(du).max(),flush=True)
    else:
        arm,tag=sys.argv[2:4]
        driver=importlib.import_module(os.environ['DRIVER'])
        sys.modules['run']=driver
        if mode=='long':
            sys.path.insert(1,str(ROOT/'src'))
            from trace_origin import run
            run(arm,int(sys.argv[4]),int(sys.argv[5]),tag)
        elif mode=='frames':
            frames(tag)
        else:
            raise ValueError(mode)
