"""Offline integrity, numerical checks, matched inputs and benchmark metadata."""
import hashlib
from pathlib import Path
import tempfile
import sys
import zipfile

import numpy as np

from energy_report import (ALL, ARMS, AUDIT, BATCHES, LABEL, PILOT, V2, V9, V10,
                           read, summarize, trace)
import confirm_energy as fast
from schedule_report import schedule, repeat
from energy_plot import plot
from check_fp import timing
from check_rounds import reprofile
from bench import env

ROOT = V2.parent/'v10'


def recompute(root,reducers):
    with tempfile.TemporaryDirectory() as td:
        out = Path(td)
        for reducer in reducers:
            reducer(root,out)
        for p in out.iterdir():
            a,b = read(p),read(root/p.name)
            assert len(a)==len(b)
            for x,y in zip(a,b):
                assert x.keys()==y.keys()
                for k in x:
                    if x[k]!=y[k]:
                        assert np.isclose(float(x[k]),float(y[k]),rtol=1e-9,atol=1e-11),(p,k,x,y)


def forces_check(root,variants,labels,test,ref=V9):
    tiles = read(root/'tiles.csv')
    audit = read(root/'audit.csv')
    forces = read(root/'forces.csv')
    for v in variants:
        checks = [r for r in tiles if r['variant']==v]
        assert [int(r['call']) for r in checks]==[0,4,9,30,101,250]
        assert not any(int(r[k]) for r in checks for k in ('missed','duplicate','duplicate_slots'))
        a = [r for r in audit if r['variant']==v]
        b = [r for r in forces if r['mode']==labels[v] and r['control']=='reference']
        assert len(a)==len(b)==21
        for x,y in zip(a,b):
            assert x['ps']==y['ps']
            np.testing.assert_allclose([float(x[k]) for k in ('ref_l2','ref_max','ref_dE')],
                                       [float(y[k]) for k in ('rel_l2','max_abs_force_kJ_mol_nm','delta_E_kJ_mol')],
                                       rtol=1e-10,atol=1e-12)
    matched = [r for r in forces if r['control']==labels[ref] and r['mode']==labels[test]]
    assert len(matched)==21 and all(int(r['components_changed'])==0 for r in matched)
    for kind in ('pair','broad'):
        a,b = [(root/f'{kind}_{v}.csv').read_bytes() for v in (ref,test)]
        assert a==b


def verify(root):
    files = set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name = line.split('  ')
        assert Path(name).parent in (Path('.'),Path('fast')) and name not in files
        files.add(name)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    assert (root/'drift.svg').read_text()==plot(root)
    assert files=={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file()}-{'SHA256SUMS'}
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None
        for name in ('src/energy.py','diagnosis/src/replay_energy.py','gen/fp7.cl'):
            assert z.read(name)
    assert env(V10)['EW']==env(V9)['EW']=='fp7'
    assert env(V10)['MD_IMPULSE']==env(V10)['MD_TORQUE']=='1'
    assert 'MD_TORQUE' not in env(V9) and 'MD_IMPULSE' not in env(V9)
    assert 'CENTER' not in env(V9+'-raw') and env(V9+'-kahan')['MD_KAHAN']=='1'
    for log,v,seeds in [('controls.log',V9,ALL[5:]),('long.log',V10,ALL)]:
        assert (root/log).read_text().splitlines()==[
            f'{action} {s} {v}' for s in seeds for action in ('Starting','Completed')]
    for log,arms in [('screen.log',ARMS),('half10.log',['half10'])]:
        assert [line.split()[:3] for line in (root/log).read_text().splitlines()]==[
            [arm,str(seed),'100'] for seed in PILOT for arm in arms]
    for seed in PILOT:
        for arm,v in [('quotient',V9),('both',V10)]:
            run = read(root/f'screen_{arm}_{seed}.csv')
            control = read(trace(root,seed,v))
            assert all(a['xv_sha256']==b['xv_sha256'] for a,b in zip(run,control))
    assert env(fast.FAST)['MD_REG']==env(fast.FAST)['MD_JOIN']=='1'
    for i in range(2):
        assert (root/'fast'/f'confirm{i}.log').read_text().splitlines()==[
            f'{action} {s} {fast.FAST}' for s in ALL[i::2] for action in ('Starting','Completed')]
    recompute(root,[summarize])
    recompute(root/'fast',[schedule,repeat])
    timing(root/'fast',fast.BATCHES,'V10F')
    reprofile(root/'fast')
    forces_check(root,AUDIT,LABEL,V10)
    forces_check(root/'fast',[V9,fast.FAST],fast.LABEL,fast.FAST)
    timing(root,BATCHES,'V10')
    reprofile(root)
    print('V10 trajectories, perturbations, force and velocity diagnostics, timings and digests verified')


if __name__=='__main__':
    verify(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT)
