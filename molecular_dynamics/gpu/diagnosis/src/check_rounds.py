"""Recompute the V7 summaries on CPU from frozen traces. No OpenMM required."""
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

from round_report import STAGES,NAMES,LABEL,read,summarize

root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results/v7'


def integrity():
    names = set()
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name = line.split('  ')
        assert Path(name).name==name and name not in names
        names.add(name)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    assert names=={p.name for p in root.iterdir()}-{'SHA256SUMS'}
    with zipfile.ZipFile(root/'source.zip') as z:
        assert z.testzip() is None
        assert {'src/round_mask.py','src/check_rounds.inc','diagnosis/src/bench_rounds.py',
                'diagnosis/src/audit_rounds.py','diagnosis/src/check_rounds.py'}<=set(z.namelist())
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        summarize(root,out)
        for p in out.iterdir():
            stored,rebuilt = read(root/p.name),read(p)
            assert len(stored)==len(rebuilt)
            for a,b in zip(stored,rebuilt):
                assert a.keys()==b.keys()
                for k in a:
                    if a[k]!=b[k]:
                        assert np.isclose(float(a[k]),float(b[k]),rtol=1e-9,atol=1e-12),(p,k,a,b)
    print('V7 hashes, previous force arrays and derived tables verified')


def reprofile(root=root):
    # Independently rebuild the events
    # tables from the device logs without loading an OpenCL library.
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for p in root.iterdir():
            if p.name.endswith(('.json','.log.gz')):
                (work/p.name).symlink_to(p)
        script = Path(__file__).resolve().parents[2]/'src/profile.py'
        subprocess.run([sys.executable,script],cwd=work,check=True)
        for stem in ('clocks','kernel','memory','module','arrays'):
            p = work/(stem+'.csv')
            assert read(p)==read(root/p.name),stem
    print('Device timings, allocations and rebuild counters recomputed')


def stress():
    data = read(root/'stress.csv')
    assert len(data)==48
    for i,r in enumerate(data):
        assert r['stage']==('reset','build','inside','escape')[i%4]
        assert int(r['rebuilt'])==(r['stage']!='inside')
        bit = int(r['far_bit'])
        expected = (True,float(r['center_nm'])>0.53802,float(r['center_nm'])>0.53802,False)[i%4]
        assert bit==expected
        d = float(r['dx_nm'])+int(r['periodic'])*4.91630
        assert not bit or d>0.5
        assert r['far_F']==r['wide_F']
        assert r['group_F']==r['wide_F' if bit else 'V2_F']
        assert len({r[k+'_E'] for k in ('V2','wide','far','group')})==1
    print('Displacement, periodic image and rebuild checks verified')


def benchmarks(root=root, stages=STAGES):
    for stage in stages:
        rows = read(root/(stage+'.csv'))
        pilot = stage=='pilot'
        expected=22 if stage=='confirm' else 55
        assert len(rows)==(10 if pilot else expected)
        with zipfile.ZipFile(root/(stage+'_raw.zip')) as z:
            assert z.testzip() is None
            assert len([p for p in z.namelist() if p.endswith('.json')])==(15 if pilot else expected)
            for r in rows:
                key = f"r{r['round']}_{r['variant']}"
                m = json.loads(z.read(key+'.json'))
                assert m['props']['DeviceName']=='Apple M2 Pro' and m['props']['Precision']=='single'
                assert m['variant']==r['variant'] and m['props']['UseCpuPme']=='false'
                assert m['seed']==int(r.get('seed',101)) and m['steps']==int(r['steps'])
                assert m['steps']==(1000 if pilot else 250 if r['round']=='-1' else 10000 if stage=='confirm' else 5000)
                assert 0<m['loop_s']==float(r['loop_s'])<float(r['wall_s'])
                assert m['init_s']==float(r['init_s'])
                energies = list(csv.DictReader(io.StringIO(z.read(key+'.csv').decode())))
                assert [int(e['step']) for e in energies]==list(range(0,m['steps']+1,250))
                assert np.isfinite([float(e['total']) for e in energies]).all()
    print('All pilot and balanced timing records verified')


def checks():
    tiles = read(root/'tiles.csv')
    assert len(tiles)==30
    assert not any(int(r[k]) for r in tiles for k in ['missed','duplicate','duplicate_slots'])
    records = read(root/'rounds.csv')
    for v in NAMES[3:]:
        for seed in (101,202):
            data = [r for r in records if r['variant']==v and int(r['seed'])==seed]
            assert [int(r['call']) for r in data]==list(range(129))
            assert [int(r['step']) for r in data]==[0,0,*range(127)]
            assert all(len({r[k] for r in data[:3]})==1 for k in data[0] if k not in ('rebuild','call'))
            assert {int(r['rebuild']) for r in data}=={0,1}
            assert not any(int(r[k]) for r in data for k in ['wrong','unguarded','escaped'])
    for r in read(root/'memory.csv'):
        width = 72 if '-round' in r['variant'] else 68
        assert int(r['list_capacity'])*width==int(r['list_alloc_B'])
    audit = read(root/'audit.csv')
    raw = read(root/'forces.csv')
    for name in NAMES:
        expected = [r for r in audit if r['variant']==name]
        rows = [r for r in raw if r['mode']==LABEL[name] and r['control']=='reference']
        assert len(expected)==len(rows)==21
        for a,b in zip(expected,rows):
            assert a['ps']==b['ps']
            np.testing.assert_allclose([float(a[k]) for k in ('ref_l2','ref_max','ref_dE')],
                                       [float(b[k]) for k in ('rel_l2','max_abs_force_kJ_mol_nm','delta_E_kJ_mol')],
                                       rtol=1e-11,atol=1e-14)
    assert all(int(r['components_changed'])==0 for r in raw
               if r['mode'] in ('far','mark') and r['control']=='wide')
    hist = read(root/'history_diff.csv')
    differing = [r for r in hist if r['forward_far']!=r['reverse_far']]
    assert all(float(r['delta_E_kJ_mol'])==0 for r in hist)
    assert all(r in differing for r in hist if float(r['delta_F_kJ_mol_nm']))
    print('Group policy: mismatched bits, forces',len(differing),
          sum(float(r['delta_F_kJ_mol_nm'])!=0 for r in hist))
    lines = (root/'long.log').read_text().splitlines()
    assert lines==[f'{status} {seed} {mode}' for seed in (101,202) for mode in ('roundfar','roundgroup')
                   for status in ('Starting','Completed')]
    for r in read(root/'drift_means.csv'):
        if r['start_ps']=='0' and r['end_ps']=='1000':
            print(r['mode'],'1 ns mean drift',r['mean_kJ_mol_ns'])
    print('List, masks, forces, two-way scans and full 1 ns windows verified')


if __name__=='__main__':
    integrity()
    benchmarks()
    reprofile()
    stress()
    checks()
