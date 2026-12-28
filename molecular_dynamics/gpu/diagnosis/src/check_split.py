"""Offline audit. No OpenMM binary, GPU or network required."""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import zipfile

import numpy as np

from split_report import BASE, MAIN, STAGES, read, summarize

here = Path(__file__).resolve().parent
root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent/'results/v6'


def integrity():
    names = set()
    for row in (root/'SHA256SUMS').read_text().splitlines():
        digest,name = row.split('  ')
        assert name not in names and Path(name).name == name
        assert hashlib.sha256((root/name).read_bytes()).hexdigest() == digest, name
        names.add(name)
    assert names == {p.name for p in root.iterdir()}-{'SHA256SUMS'}
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None
        kernel = z.read('gen/far8.cl')
        assert b'r>=0.5f && r<1.0f' in kernel
        assert kernel.split(b'float erfcAlphaR=')[1] == z.read('gen/dual.cl').split(b'float erfcAlphaR=')[1]
        assert z.read('diagnosis/results/v5/screen.cl') == (here.parent/'results/v5/screen.cl').read_bytes()
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        summarize(root,tmp)
        for p in tmp.iterdir():
            expected, actual = read(root/p.name), read(p)
            assert len(expected)==len(actual)
            for a,b in zip(expected,actual):
                assert a.keys()==b.keys()
                for k,value in a.items():
                    if value!=b[k]:
                        assert np.isclose(float(value),float(b[k]),rtol=1e-9,atol=1e-13),(p,k,a,b)
    print('Checksums, kernels and derived tables verified')


def timing():
    for stage in STAGES:
        rows = read(root/(stage+'.csv'))
        with zipfile.ZipFile(root/(stage+'_raw.zip')) as z:
            assert z.testzip() is None
            jsons = [n for n in z.namelist() if n.endswith('.json')]
            assert len(jsons)==(15 if stage=='pilot' else 18)
            assert len(rows)==(10 if stage=='pilot' else 18)
            for r in rows:
                key = 'r'+r['round']+'_'+r['variant']
                meta = json.loads(z.read(key+'.json'))
                assert meta['variant']==r['variant'] and meta['steps']==int(r['steps'])
                assert meta['props']['DeviceName']=='Apple M2 Pro' and meta['props']['Precision']=='single'
                assert meta['props']['UseCpuPme']=='false'
                assert meta['seed']==int(r.get('seed',101))
                assert 0<meta['loop_s']==float(r['loop_s'])<float(r['wall_s'])
                assert meta['init_s']==float(r['init_s'])
                data = list(csv.DictReader(io.StringIO(z.read(key+'.csv').decode())))
                assert [int(x['step']) for x in data]==list(range(0,meta['steps']+1,250))
                assert np.all(np.isfinite([float(x['total']) for x in data]))
        if stage!='pilot':
            assert sum(int(r['order'])==0 and r['variant']==BASE and int(r['round'])>=0 for r in rows)==4
    print('All timing stages verified, including pilot and holdouts')


def verify_frames(audit, comparisons):
    fields = {r['variant'] for r in audit} | {'reference'}
    force, energy = {}, {}
    with np.load(root/'frames.npz', allow_pickle=False) as data:
        for name in fields:
            key = data['key_'+name].item()
            f = data['force_'+key]
            assert f.shape==(21,8867,3) and np.isfinite(f).all()
            assert hashlib.sha256(f.tobytes()).hexdigest()==key
            force[name] = f
            energy[name] = data['energy_'+name]
            assert energy[name].shape==(21,) and np.isfinite(energy[name]).all()
    for r in audit:
        i, name = int(r['ps'])//50, r['variant']
        for tag, control in [('ref','reference'),('stock','stock')]:
            f0 = force[control][i]
            delta = force[name][i]-f0
            metrics = np.linalg.norm(delta)/np.linalg.norm(f0), abs(delta).max(), energy[name][i]-energy[control][i]
            recorded = [float(r[tag+'_'+k]) for k in ('l2','max','dE')]
            np.testing.assert_allclose(metrics,recorded,rtol=1e-11,atol=1e-14)
    for r in comparisons:
        i, name = int(r['ps'])//50, r['variant']
        f0,f = force[BASE][i], force[name][i]
        assert hashlib.sha256(f.tobytes()).hexdigest()==r['force_sha256']
        assert hashlib.sha256(f0.tobytes()).hexdigest()==r['base_sha256']
        assert np.count_nonzero(f-f0)==int(r['changed_components'])
        np.testing.assert_allclose([np.linalg.norm(f-f0)/np.linalg.norm(f0), abs(f-f0).max(),
                                    energy[name][i], energy[BASE][i]],
                                   [float(r[k]) for k in ('rel_l2','max_delta_kJ_mol_nm','energy_kJ_mol','base_kJ_mol')],
                                   rtol=1e-11, atol=1e-14)
    print('All 21 direct-group force and energy snapshots reproduced from raw arrays')


def accuracy():
    tiles = read(root/'tiles.csv')
    assert len(tiles)==30 and all(not any(int(r[k]) for k in ('missed','duplicate','duplicate_slots')) for r in tiles)
    audit = read(root/'audit.csv')
    assert len(audit)==147
    comparisons = read(root/'force_pairs.csv')
    assert len(comparisons)==84
    verify_frames(audit, comparisons)
    assert (root/'long.log').read_text().splitlines()==['Starting 101','Completed 101','Starting 202','Completed 202']
    assert all(r['digest_matches']==r['digest_total']=='33' for r in read(root/'alternating.csv'))
    for name in [BASE,MAIN,BASE+'-far8wide',BASE+'-far8mask',MAIN+'-early']:
        records = [r for r in audit if r['variant']==name]
        assert [int(r['ps']) for r in records]==list(range(0,1001,50))
        assert len([r for r in tiles if r['variant']==name])==6
        print(name, 'max relative L2 vs Reference, abs dE',
              max(float(r['ref_l2']) for r in records),max(abs(float(r['ref_dE'])) for r in records))
    primary = [r for r in comparisons if r['variant']==MAIN]
    assert len(primary)==21 and all(int(r['changed_components'])>0 for r in primary)
    assert all(np.isfinite(float(r['rel_l2'])) for r in comparisons)
    for row in read(root/'drift.csv'):
        if int(row['samples'])==2001:
            print(row['seed'],row['variant'],'slope kJ/(mol ns)',row['slope_kJ_mol_ns'])
    pairs = read(root/'gradient.csv')
    assert len(pairs)==24
    for row in pairs:
        assert float(row['net_force'])==0 and float(row['reverse_force_diff'])==0
        assert float(row['reverse_energy_diff'])==0
        assert np.isfinite(float(row['relative_l2']))
    for name in ('pair_v2','pair_far8','pair_wide'):
        data = read(root/(name+'.csv'))
        assert len(data)==278
        for r in data:
            if float(r['r_nm'])>=1:
                assert float(r['energy_kJ_mol'])==float(r['force_kJ_mol_nm'])==0
    print('Single-pair sweeps and cutoff checks passed')


if __name__=='__main__':
    integrity()
    timing()
    accuracy()
