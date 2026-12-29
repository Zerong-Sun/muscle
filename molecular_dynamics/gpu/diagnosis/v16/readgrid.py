"""Exact before-FFT grid and global update diagnostics, never used for timings."""
import csv
from hashlib import sha256
import importlib
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from tasks import ARCH, MODES, config, verify

SIZE=42*40*36
WIDTH=4+2*SIZE
HEADER='arm phase call terms local low_updates high_updates bits grid_sha256'

def bits(arm):
    return 18 if arm!='V14' and MODES[arm][0] in (4,5,7,8) else 17

def decode(row,arm):
    grid=row[4:].reshape(2,SIZE).astype(np.int64)
    return grid[0]+(grid[1]<<bits(arm))

def digest(grid):
    return sha256(grid.astype('<i8',copy=False).tobytes()).hexdigest()

def collect():
    driver=importlib.import_module(os.environ['DRIVER'])
    ctx,it,_=driver.context(split=True)
    p=Path(os.environ['V16_DUMP'])
    with np.load('initial_101.npz') as a:
        ctx.setPositions(a['x'])
        ctx.setVelocities(a['v'])
    if p.exists():
        print("setup grids",p.stat().st_size//(4*WIDTH),flush=True)
        p.rename(p.with_suffix(".setup"))
    it.step(96)
    assert p.stat().st_size==97*4*WIDTH,p.stat().st_size
    # Discontinuous translation forces stale-tile fallback and periodic wrapping.
    offset=np.array([2.307,-1.507,1.847])
    for x in np.load(ARCH/'v15/held.npz')['x']:
        for shift in (0,offset):
            ctx.setPositions(x+shift)
            ctx.getState(forces=True,groups=4)
    assert p.stat().st_size==137*4*WIDTH,p.stat().st_size

def launch(arm):
    env=config(arm)
    if arm=='V14':
        env['OPENMM_PLUGIN_DIR']=str(Path('auditplugin').resolve())
    log=Path('grid_'+arm+'.log')
    buf=Path('grid_'+arm+'.bin')
    assert not buf.exists()
    env['V16_DUMP']=str(buf)
    with log.open('x') as f:
        subprocess.run([sys.executable,__file__,'child'],stdout=f,stderr=f,env=env,check=True)
    verify(log,arm,True)
    return np.fromfile(buf,dtype='<i4').reshape(137,WIDTH)

def batch(arms):
    with open('updates.csv','x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(HEADER.split())
        base=launch('V14')
        for arm in ['V14',*arms]:
            run=base if arm=='V14' else launch(arm)
            for j,row in enumerate(run):
                a=decode(row,arm)
                assert np.array_equal(a,decode(base[j],'V14')),(arm,j)
                w.writerow([arm,'NVE' if j<97 else 'jump',j,*row[:4],bits(arm),digest(a)])
            f.flush()
            np.savez_compressed(f'grid_{arm}.npz',raw=run[[0,31,32,96,98]],indices=[0,31,32,96,98])
            print(arm,'all grids equal',run[:97,:4].mean(axis=0),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='child':
        collect()
    else:
        batch(sys.argv[1:])
