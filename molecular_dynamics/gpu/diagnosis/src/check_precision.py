"""Rebuild V12 diagnostics and paired estimates. No device or OpenMM required."""
from hashlib import sha256
from pathlib import Path
import sys
import zipfile
import numpy as np

from bench_precision import NAMES, LABEL, V11, V12, BATCHES
from check_energy import recompute, forces_check
from check_fp import timing
from check_rounds import reprofile
from precision_plot import plot
from precision_report import PREV, NEW, SEEDS, PILOT, FACTOR, SHORT, CHOSEN, path, summarize, read
from bench import env


def verify_series(root):
    records={}
    for name in ['control','tight','sweep','sync','confirm0','confirm1','compare0','compare1']:
        for line in (root/(name+'.log')).read_text().splitlines():
            tag,arm,s,ps,slope,peak,end=line.split()
            filename=f'{tag}_{arm}_{s}.csv'
            assert filename not in records
            records[filename]=(int(ps),float(slope),float(peak),float(end))
    files=[path(root,s,CHOSEN) for s in SEEDS]+[path(root,s,'bond100') for s in NEW]
    files.extend(path(root,s,a) for s in PILOT for a in FACTOR)
    files.extend(root/f'screen_{arm}_{s}.csv' for s in PILOT for arm in SHORT)
    assert set(records)=={p.name for p in files} and len(files)==41
    mass=np.loadtxt(root/'mass.csv',delimiter=',',skiprows=1)
    assert np.array_equal(mass[:,0],np.arange(8867)) and np.all(mass[:,1]>0)
    assert np.loadtxt(root/'constraints.csv',delimiter=',',skiprows=1).shape==(8576,3)
    for p in files:
        rows=read(p)
        ps,slope,peak,end=records[p.name]
        assert len(rows)==2*ps+1
        e=np.array([float(r['total_kJ_mol']) for r in rows])
        cm=np.array([float(r['Kcm_kJ_mol']) for r in rows])
        v=np.array([[float(r[k]) for k in ('vx','vy','vz')] for r in rows])
        np.testing.assert_allclose(.5*mass[:,1].sum()*(v*v).sum(axis=1),cm,rtol=1e-11,atol=1e-18)
        fit=np.polyfit(np.arange(len(e))*.0005,e,1)[0]
        np.testing.assert_allclose([fit,cm.max(),float(rows[-1]['displacement_nm'])],[slope,peak,end],rtol=1e-8,atol=1e-9)


def check(root):
    seen=set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ')
        assert name==Path(name).name and name not in seen
        assert sha256((root/name).read_bytes()).hexdigest()==digest,name
        seen.add(name)
    assert seen=={f.name for f in root.iterdir()}-{'SHA256SUMS'}
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None and z.read('src/precision.py')
    with zipfile.ZipFile(root/'steps.zip') as z:
        assert z.testzip() is None
        if 'pilot/water_bond100.csv' in z.namelist():
            raw=z.read('pilot/water_bond100.csv').splitlines()
            again=z.read('water_bond100.csv').splitlines()
            assert raw==[b','.join(r.split(b',')[:8]) for r in again]
    assert (root/'drift.svg').read_text()==plot(root)
    verify_series(root)
    recompute(root,[summarize])
    forces_check(root,NAMES,LABEL,V12,V11)
    timing(root,BATCHES,'V12',len(NAMES))
    reprofile(root)
    events=read(root/'kernel.csv')
    for v,count in zip(NAMES,[1000,1000,10,10,10,10]):
        for kernel in ('calcCenterOfMassMomentum','removeCenterOfMassMomentum'):
            assert [int(r['count']) for r in events if r['variant']==v and r['kernel']==kernel]==[count]
    assert env(V12)['MD_SYNC']==env(V12)['MD_POLISH_TIGHT']=='1'
    assert 'MD_SYNC' not in env(V11)
    assert all(k not in env(V12) for k in ['MD_LOCAL','MD_DIRECT','MD_MESH','MD_REPORT','MD_UPLOAD'])
    print('V12: 14 matched seeds, 6 long controls, 18 screens, impulse work, force replay and timings verified')


if __name__=='__main__':
    check(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else PREV.parent/'v12')
