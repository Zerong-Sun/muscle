"""Offline V8 archive validation. No GPU or OpenMM installation required."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import zipfile

import numpy as np

from joint_report import LABEL, NAMES, STAGES, read, select, summarize
from check_rounds import benchmarks, reprofile
from joint import MODES, formula
from fit_joint import DEFAULT, derived


def validate(root):
    names=set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ')
        assert Path(name).name==name and name not in names
        names.add(name)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    assert names=={p.name for p in root.iterdir()}-{'SHA256SUMS'}
    fits=json.loads((root/'joint.json').read_text())
    assert fits==json.loads(DEFAULT.read_text())
    assert fits['grad12']==derived(fits['joint7'])
    assert len(read(root/'search.csv'))==4*3*49
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None
        assert z.read('src/joint.json')==(root/'joint.json').read_bytes()
        for name in MODES:
            source=formula(name)
            assert source in z.read('gen/'+name+'.cl').decode()
            assert source in (root/f'screen_{name}.cl').read_text()
            assert 'if (' not in source and '?' not in source
    runs=read(root/'device.csv')
    assert {r['variant'] for r in runs}=={'dual','even7',*fits}
    for r in runs:
        assert r['gpu']=='Apple M2 Pro' and int(r['n'])==2**23
        assert all(np.isfinite(float(r[k])) and float(r[k])>0
                   for k in ('rms_U','max_U','rms_S','max_S','min_U','min_S'))
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)
        summarize(root,out)
        for p in out.iterdir():
            a,b=read(root/p.name),read(p)
            assert len(a)==len(b)
            for x,y in zip(a,b):
                assert x.keys()==y.keys()
                for k in x:
                    if x[k]!=y[k]:
                        assert np.isclose(float(x[k]),float(y[k]),rtol=1e-9,atol=1e-12),(p,k,x,y)
    print('V8 archive, generated expressions, analytic and measurement tables verified')


def checks(root):
    tiles=read(root/'tiles.csv')
    assert len(tiles)==30
    for v in NAMES:
        assert [int(r['call']) for r in tiles if r['variant']==v]==[0,4,9,30,101,250]
    assert not any(int(r[k]) for r in tiles for k in ['missed','duplicate','duplicate_slots'])
    raw=read(root/'forces.csv')
    audit=read(root/'audit.csv')
    for v in NAMES:
        a=[r for r in raw if r['mode']==LABEL[v] and r['control']=='reference']
        b=[r for r in audit if r['variant']==v]
        assert len(a)==len(b)==21
        for x,y in zip(a,b):
            assert x['ps']==y['ps']
            np.testing.assert_allclose([float(x[k]) for k in ('rel_l2','max_abs_force_kJ_mol_nm','delta_E_kJ_mol')],
                                       [float(y[k]) for k in ('ref_l2','ref_max','ref_dE')],rtol=1e-10,atol=1e-12)
    for r in read(root/'gradient.csv'):
        assert not any(float(r[k]) for k in ('reverse_force_diff','reverse_energy_diff','net_force'))
    for r in read(root/'broad.csv'):
        assert float(r['reverse_F'])==float(r['reverse_E'])==0
    selected=select(read(root/'balanced.csv'))
    assert (root/'long.log').read_text().splitlines()==[
        f'{status} {seed} {v}' for seed in (101,202) for v in selected for status in ('Starting','Completed')]
    for r in read(root/'drift_means.csv'):
        if r['start_ps']=='0' and r['end_ps']=='1000':
            print(r['mode'],'1 ns mean drift',r['mean_kJ_mol_ns'])
    print('V8 list coverage, forces, sweeps and four 1 ns trajectories verified')


if __name__=='__main__':
    root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results/v8'
    validate(root)
    benchmarks(root, STAGES)
    reprofile(root)
    checks(root)
