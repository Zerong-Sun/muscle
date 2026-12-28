"""V11 offline verification. Uses NumPy and the archived V2, V9 and V10F inputs."""
import gzip
import hashlib
from pathlib import Path
import sys
import zipfile

import numpy as np

from bench_origin import NAMES, BATCHES, LABEL, CM, V11
from check_energy import recompute, forces_check
from check_fp import timing
from check_rounds import reprofile
from origin_report import OLD, NEW, SEEDS, PILOT, MODES, FAST, summarize, path
from energy_report import V2, read
from origin_plot import plot
from bench import env


def check(root):
    seen = set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name = line.split('  ')
        assert name==Path(name).name and name not in seen
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
        seen.add(name)
    assert seen=={f.name for f in root.iterdir()}-{'SHA256SUMS'}
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None and z.read('src/origin.py')
    assert (root/'drift.svg').read_text()==plot(root)
    recompute(root,[summarize])
    forces_check(root,NAMES,LABEL,V11,FAST)
    timing(root,BATCHES,'V11',len(NAMES))
    reprofile(root)
    for name in ('gradient.csv','broad.csv'):
        keys = ('reverse_force_diff','reverse_energy_diff','net_force') if name=='gradient.csv' else ('reverse_F','reverse_E')
        assert all(float(r[k])==0 for r in read(root/name) for k in keys)
    events = read(root/'kernel.csv')
    for v,count in zip(NAMES,[1000,1000,10,10]):
        for k in ('calcCenterOfMassMomentum','removeCenterOfMassMomentum'):
            assert [int(r['count']) for r in events if r['variant']==v and r['kernel']==k]==[count]
    with gzip.open(root/'disabled.log.gz','rt') as log:
        kernels = [s.split(',')[1] for s in log if s.startswith('E,')]
    assert kernels.count('integrateVerletPart1')==1000
    assert not any('CenterOfMassMomentum' in k for k in kernels)
    assert env(CM)['MD_CM']==env(V11)['MD_CM']=='100' and 'MD_CM' not in env(FAST)
    assert env(V11)['MD_BOND']==env(V11)['MD_CARRY']=='1'
    assert 'MD_CARRY' not in env(CM)
    assert (root/'controls.log').read_text().splitlines()==[
        f'{k} {s} {FAST}' for s in NEW for k in ('Starting','Completed')]
    for i in range(2):
        lines = (root/f'long{i}.log').read_text().splitlines()
        assert [int(x.split()[2]) for x in lines]==list(SEEDS[i::2])
    logs = ['screen','refine','factor','long0','long1']
    records = {}
    for name in logs:
        for line in (root/(name+'.log')).read_text().splitlines():
            if name=='refine' and line in MODES:
                continue
            tag,mode,seed,ps,slope,peak,end = line.split()
            filename = f'{tag}_{mode}_{seed}.csv'
            assert filename not in records
            records[filename] = (int(ps),float(slope),float(peak),float(end))
    mass = np.loadtxt(root/'mass.csv',delimiter=',',skiprows=1)
    assert np.array_equal(mass[:,0],np.arange(8867)) and np.all(mass[:,1]>0)
    total = mass[:,1].sum()
    groups = [(path(root,s,'bond100'),s) for s in SEEDS]
    groups.extend((path(root,s,v),s) for s in PILOT for v in ('cm100','bond'))
    groups.extend((root/f'screen_{v}_{s}.csv',s) for s in PILOT for v in MODES[1:])
    assert set(records)=={p.name for p,s in groups}
    for file,seed in groups:
        rows = read(file)
        v = np.array([[float(r[k]) for k in ('vx','vy','vz')] for r in rows])
        kinetic = np.array([float(r['Kcm_kJ_mol']) for r in rows])
        ps,slope,peak,end = records[file.name]
        assert len(rows)==2*ps+1
        e = np.array([float(r['total_kJ_mol']) for r in rows])
        fit = np.polyfit(np.arange(len(e))*.0005,e,1)[0]
        np.testing.assert_allclose([fit,kinetic.max(),float(rows[-1]['displacement_nm'])],
                                   [slope,peak,end],rtol=1e-9,atol=1e-10)
        np.testing.assert_allclose(.5*total*(v*v).sum(axis=1),kinetic,rtol=1e-11,atol=1e-18)
        folder = V2 if seed<=202 else OLD.parent/'v9' if seed<=505 else OLD if seed<=808 else root
        with np.load(folder/f'initial_{seed}.npz') as init:
            np.testing.assert_allclose(mass[:,1]@init['v']/total,v[0],atol=1e-14)
    print('V11 coordinate, momentum, energy, force, timing and digest checks passed')


if __name__=='__main__':
    check(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else OLD.parent/'v11')
