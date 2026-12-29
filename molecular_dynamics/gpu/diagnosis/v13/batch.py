"""Measure fixed-work Villin trajectory batches including write, readback and relabelling.

No checkpoint semantics. Never reuse an OpenMM context across independent replicas.
"""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import importlib
import json
import os
import subprocess
import sys
import time
import numpy as np

from trials import config

# Name, arm, worker count, tasks per interpreter. A task always has a fresh context.
MODES = {'V12_serial':('V12',1,1), 'V13_serial':('V12_split',1,1),
         'V13_pool1':('V12_split',1,4), 'V13_pool2':('V12_split',2,2),
         'V13_pool4':('V12_split',4,1)}
FORCE_LIMIT = 1e-4
ENERGY_LIMIT = 1.0
TASKS = 4
ROUNDS = 5
STEPS = 1000


def order(i):
    keys=list(MODES)
    return [keys[(j+i)%len(keys)] for j in (0,1,4,2,3)]


def digest(arrays):
    h=sha256()
    for k in sorted(arrays):
        a=arrays[k]
        h.update(str((k,a.shape,a.dtype.str)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def quality(data,check,steps):
    n=steps//250
    assert set(data)=={'step','x','v','force','box','U','K'}
    assert set(check)=={'force','U'}
    assert np.array_equal(data['step'],np.arange(250,steps+1,250))
    assert data['box'].shape==(n,3,3) and np.all(np.linalg.det(data['box'])>0)
    for k in ('x','v','force'):
        assert data[k].shape==(n,8867,3)
    assert check['force'].shape==data['force'].shape
    assert data['U'].shape==data['K'].shape==check['U'].shape==(n,)
    assert all(np.isfinite(v).all() for a in (data,check) for v in a.values())
    f=data['force'].reshape(n,-1)
    error=np.linalg.norm(check['force'].reshape(n,-1)-f,axis=1)/np.linalg.norm(f,axis=1)
    du=abs(check['U']-data['U'])
    return dict(state_sha256=digest(data), replay_sha256=digest(check),
                frames=n, max_rel_F=float(error.max()), max_abs_dU=float(du.max()),
                accepted=int(((error<=FORCE_LIMIT)&(du<=ENERGY_LIMIT)).sum()))


def simulate(folder,seed,steps):
    start=time.perf_counter()
    driver=importlib.import_module(os.environ['DRIVER'])
    ctx,integ,props=driver.context()
    ctx.setVelocitiesToTemperature(300*driver.u.kelvin,seed)
    ctx.applyVelocityConstraints(1e-6)
    ready=time.perf_counter()
    rows=[]
    for step in range(250,steps+1,250):
        integ.step(250)
        st=ctx.getState(positions=True,velocities=True,forces=True,energy=True)
        rows.append(dict(step=step, x=st.getPositions(asNumpy=True)._value,
                         v=st.getVelocities(asNumpy=True)._value,
                         force=st.getForces(asNumpy=True)._value,
                         box=st.getPeriodicBoxVectors(asNumpy=True)._value,
                         U=st.getPotentialEnergy()._value, K=st.getKineticEnergy()._value))
    output={key:np.array([r[key] for r in rows]) for key in rows[0]}
    built=time.perf_counter()
    path=folder/f'{seed}.npz'
    tmp=path.with_suffix('.part')
    with tmp.open('xb') as f:
        np.savez(f,**output)
        f.flush()
        os.fsync(f.fileno())
    if path.exists():
        raise FileExistsError(path)
    tmp.rename(path)
    with np.load(path,allow_pickle=False) as f:
        data=dict(f)
    assert all(np.array_equal(v,data[k]) for k,v in output.items())
    loaded=time.perf_counter()
    # This destroys integrator compensation. Only replay a finished trajectory.
    F,U=[],[]
    for x,box in zip(data['x'],data['box']):
        assert np.array_equal(box,data['box'][0])
        ctx.setPositions(x)
        state=ctx.getState(forces=True,energy=True)
        F.append(state.getForces(asNumpy=True)._value)
        U.append(state.getPotentialEnergy()._value)
    check=dict(force=np.array(F),U=np.array(U))
    info=quality(data,check,steps)
    with (folder/f'{seed}.replay.npz').open('xb') as f:
        np.savez(f,**check)
    info.update(seed=seed,steps=steps,version=driver.mm.__version__,props=props,
                arm=os.environ['VARIANT'],size=path.stat().st_size,
                setup_s=ready-start,simulation_s=built-ready,io_s=loaded-built,
                replay_s=time.perf_counter()-loaded)
    with (folder/f'{seed}.json').open('x') as f:
        json.dump(info,f,indent=2)


def experiment():
    from preflight import replay,signatures
    from trials import ARCH
    version=ARCH/'v12'
    build=signatures(version,Path('plugin/libOpenMMOpenCL.dylib'),Path('gen'))
    replay(Path('long_V12_101.csv'),version/'confirm_close_101.csv')
    assert build in Path('preflight.log').read_text().split()
    root=Path('batch')
    root.mkdir()
    with (root/'runs.jsonl').open('x') as out:
        for i in range(-1,ROUNDS):
            seeds=[51001+101*(i*TASKS+k) for k in range(TASKS)]
            steps=250 if i<0 else STEPS
            for index,name in enumerate(order(i)):
                arm,n,count=MODES[name]
                env=config(arm)
                folder=root/f'r{i}_{name}'
                folder.mkdir()
                def run(group):
                    cmd=[sys.executable,__file__,'worker',str(folder),str(steps),*map(str,group)]
                    with (folder/f'{group[0]}.log').open('x') as log:
                        subprocess.run(cmd,env=env,check=True,stdout=log,stderr=log)
                start=time.perf_counter()
                with ThreadPoolExecutor(n) as pool:
                    list(pool.map(run,[seeds[k:k+count] for k in range(0,TASKS,count)]))
                elapsed=time.perf_counter()-start
                record=dict(round=i,order=index,mode=name,seeds=seeds,steps=steps,
                            build=build,workers=n,wall_s=elapsed)
                print(json.dumps(record),file=out,flush=True)
                print(i,name,elapsed,flush=True)


if __name__=='__main__':
    if sys.argv[1:2]==['worker']:
        for seed in sys.argv[4:]:
            simulate(Path(sys.argv[2]),int(seed),int(sys.argv[3]))
    else:
        experiment()
