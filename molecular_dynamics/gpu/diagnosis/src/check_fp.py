"""Rebuild V9 summary tables offline; --gpu also replays every search candidate."""
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

import numpy as np

from fp_report import BATCHES, LABEL, NAMES, OLD, read, summarize
from fp_search import Device, FIELDS, SCALE, WEIGHT, OLD as V8_FIT, encode, grid, measure, HERE
from fp_verify import finalists
from long_fp import simulations
from check_rounds import reprofile
import finite


def check_search(root):
    rows=read(root/'search.csv')
    c=np.load(root/'candidates.npy')
    assert c.shape==(len(rows),24) and np.isfinite(c).all()
    assert np.array_equal(c[0],encode(V8_FIT))
    assert len(set(v.tobytes() for v in c))==len(rows)
    for i,row in enumerate(rows):
        assert i==int(row['id']) and len(row['output_sha256'])==64
        m=np.array([float(row[k]) for k in FIELDS])
        score=np.sqrt(np.average((m/SCALE)**2,weights=WEIGHT))
        assert np.isclose(score,float(row['score']),atol=1e-14,rtol=1e-12)
    ids=finalists(root)
    assert np.array_equal(c[ids['V9']],json.loads((root/'fp7.json').read_text()))
    assert np.array_equal(c[ids['V9']],json.loads(Path(finite.__file__).with_name('fp7.json').read_text()))
    with np.load(root/'holdout.npz') as archive:
        x=archive['distance']
        assert len(np.unique(x))==65536 and not np.any((x*2**24)%2048==1024)
        for name in ids:
            assert np.array_equal(archive[name],archive['search_'+name])
    dense=read(root/'dense.csv')
    assert [r['mode'] for r in dense]==['V2','V8','V9']
    for r in dense:
        assert r['gpu']=='Apple M2 Pro' and int(r['n'])==2**23
    previous=read(OLD/'device.csv')
    for r,variant in zip(dense,('dual','even7')):
        assert r['output_sha256']==next(x['hash'] for x in previous if x['variant']==variant)
    print('V9 objective and winner verified',len(rows),ids)


def gpu_replay(root):
    import os
    rows=read(root/'search.csv')
    c=np.load(root/'candidates.npy')
    data=grid((np.arange(8192)+.5)/8192)
    current=Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            subprocess.run(['clang++','-std=c++17','-O2',HERE/'rounding.cpp',
                            '-framework','OpenCL','-o','rounding'],check=True)
            with Device() as gpu:
                for i in range(0,len(rows),64):
                    batch=c[i:i+64]
                    for j,v in enumerate(gpu.evaluate(batch,data[0])):
                        record=rows[i+j]
                        assert hashlib.sha256(v.tobytes()).hexdigest()==record['output_sha256'],i+j
                        _,metrics=measure(batch[j],data,v)
                        np.testing.assert_allclose(metrics,[float(record[k]) for k in FIELDS],
                                                   rtol=1e-10,atol=1e-15)
        finally:
            os.chdir(current)
    print('Device recomputation verified for every candidate and output digest')


def integrity(root):
    names=set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ')
        assert Path(name).name==name and name not in names
        names.add(name)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    assert names=={p.name for p in root.iterdir()}-{'SHA256SUMS'}
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None
        for name in ('literal_V9.cl','dense_V9.cl','gen/fp7.cl'):
            assert finite.formula() in z.read(name).decode()
        assert z.read('src/fp7.json')==(root/'fp7.json').read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)
        summarize(root,out)
        for p in out.iterdir():
            data,copy=read(root/p.name),read(p)
            assert len(data)==len(copy)
            for x,y in zip(data,copy):
                assert x.keys()==y.keys()
                for k in x:
                    if x[k]!=y[k]:
                        assert np.isclose(float(x[k]),float(y[k]),rtol=1e-9,atol=1e-12),(p,k,x,y)
    print('V9 hashes, sources and derived tables verified')


def timing(root,batches=BATCHES,version="V9",width=3):
    for stage,(_,steps) in batches.items():
        rows=read(root/(stage+'.csv'))
        with zipfile.ZipFile(root/(stage+'_raw.zip')) as z:
            assert z.testzip() is None and len(z.namelist())==3*13*width
            for r in rows:
                key=f"r{r['round']}_{r['variant']}"
                m=json.loads(z.read(key+'.json'))
                assert m['props']['DeviceName']=='Apple M2 Pro' and m['props']['Precision']=='single'
                assert m['props']['UseCpuPme']=='false' and m['variant']==r['variant']
                assert m['seed']==int(r['seed']) and m['steps']==int(r['steps'])
                assert m['steps']==(250 if r['round']=='-1' else steps)
                assert 0<m['loop_s']==float(r['loop_s'])<float(r['wall_s'])
                assert m['init_s']==float(r['init_s'])
                energies=list(csv.DictReader(io.StringIO(z.read(key+'.csv').decode())))
                assert [int(e['step']) for e in energies]==list(range(0,m['steps']+1,250))
                assert np.isfinite([float(e['total']) for e in energies]).all()
    print(version,'matched timing metadata and energy logs verified')


def checks(root):
    tiles=read(root/'tiles.csv')
    assert len(tiles)==18
    assert not any(int(r[k]) for r in tiles for k in ['missed','duplicate','duplicate_slots'])
    raw=read(root/'forces.csv')
    audit=read(root/'audit.csv')
    for v in NAMES:
        assert [int(r['call']) for r in tiles if r['variant']==v]==[0,4,9,30,101,250]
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
    for file,mode in [('controls.log','controls'),('long.log','test')]:
        assert (root/file).read_text().splitlines()==[
            f'{status} {seed} {v}' for seed,v in simulations(mode) for status in ('Starting','Completed')]
    for r in read(root/'drift_means.csv'):
        if (r['group'],r['start_ps'],r['end_ps'])==('all','0','1000'):
            print(r['mode'],'5-seed 1 ns drift',r['mean_kJ_mol_ns'])
    print('V9 list checks, forces, sweeps and 15 matched trajectories verified')


if __name__=='__main__':
    args=[a for a in sys.argv[1:] if a!='--gpu']
    root=Path(args[0]).resolve() if args else HERE.parent/'results/v9'
    integrity(root)
    check_search(root)
    timing(root)
    reprofile(root)
    checks(root)
    if '--gpu' in sys.argv:
        gpu_replay(root)
