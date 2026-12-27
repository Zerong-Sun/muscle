"""Offline checks. Only NumPy and the archived files are needed."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

src=Path(__file__).resolve().parent
gpu=src.parents[1]
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else src.parent/'results/v2'
v='wg128-narrow-dual-wide-center'
new=v+'-motion-rank'


def rows(name, folder=base):
    with (folder/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def totals(data,key):
    return sum(int(r[key]) for r in data)


windows=rows('windows',src.parent/'results/v1')
assert len(windows)==38 and totals(windows,'steps')==247
expected={(w['seed'],w['start']):w for w in windows}
pred=rows('predict')
assert len(pred)==4*247
for model in ('fixed','shifted','tight','cone'):
    data=[r for r in pred if r['model']==model]
    assert len(data)==247 and not totals(data,'misses')
    for key,w in expected.items():
        series=[r for r in data if (r['seed'],r['start'])==key]
        assert [int(r['step'])-int(w['start']) for r in series]==list(range(int(w['steps'])))
        assert totals(series,'hits')==int(w['step_hits_sum'])
        for r in series:
            z={k:int(a) for k,a in r.items() if k!='model'}
            assert z['hits']<=z['candidates']<=z['persistent_candidates']<=int(w['bound_hits'])
            assert z['ordered']<=z['persistent_ordered']<=int(w['bound_ordered'])
            assert z['ordered']<=z['whole_tile_ordered']<=32*z['tiles']
            assert z['tiles']==int(w['tiles'])==sum(z[f'blocks{i}'] for i in range(0,33,8))
            assert z['packed_rounds']==sum(i*z[f'blocks{i}'] for i in range(0,33,8))
            assert z['hits']<=32*z['adaptive_rounds']<=1024*(z['tiles']-z['adaptive_skipped'])
    print(model,'exceptions, unguarded misses',totals(data,'exceptions'),totals(data,'unguarded_misses'))
    for key in ['candidates','persistent_candidates','ordered','persistent_ordered','outer_rounds',
                'whole_tile_ordered','packed_rounds','adaptive_rounds','adaptive_skipped']:
        print(key,totals(data,key)/(247 if 'candidates' in key else totals(data,'tiles')))
rigid=rows('rigid')
assert len(rigid)==5*247
for name in ('static','linear','rotated','ballistic','rigid'):
    a=[r for r in rigid if r['predictor']==name and int(r['start'])]
    assert len(a)==234
    print(name,'H RMS nm',np.sqrt(np.mean([float(r['H_rms_nm'])**2 for r in a])))

replay=rows('replay')
assert len(replay)==7 and totals(replay,'different_columns')==0
sample=[r for r in pred if r['seed']=='101' and r['start']=='6' and r['model']=='tight']
for a,b in zip(replay,sample):
    assert a['step']==b['step'] and a['tiles']==b['tiles']
    assert int(a['hits'])-int(a['float_only'])+int(a['double_only'])==int(b['hits'])
    assert float(a['max_boundary_distance_nm'])<.00002
print('OpenCL rounds', totals(replay,'active_rounds')/totals(replay,'tiles'))
device=rows('device')
assert len(device)==258
for seed in ('101','202'):
    frames=sorted([r for r in device if r['seed']==seed],key=lambda r:int(r['frame']))
    assert [int(r['step']) for r in frames]==[0,*range(128)]
    assert frames[0]['tiles']=='8429'
    for r in frames:
        assert r['missing']==r['duplicate']=='0'
        assert int(r['all_hits'])==int(r['ordinary_hits'])+int(r['excluded_tile_hits'])
tiles=rows('tiles')
assert len(tiles)==18 and all(r['missed']==r['duplicate']==r['duplicate_slots']=='0' for r in tiles)
for name in [v,v+'-rank',new]:
    a=[r for r in rows('audit') if r['variant']==name]
    assert len(a)==21
    print(name,'max abs ref L2, force component, dE',
          [max(abs(float(r[k])) for r in a) for k in ('ref_l2','ref_max','ref_dE')])

data=rows('motion_bench')
raw=gzip.decompress((base/'motion_bench.txt.gz').read_bytes()).decode()
logs=dict(re.findall(r'\n--- (r[^\n]+) ---\n(.*?)(?=\n--- |\Z)',raw,re.S))
assert len(data)==30 and len(logs)==3*35
for r in data:
    meta=json.loads(logs['r'+r['round']+'_'+r['variant']+'.json'])
    assert meta['steps']==5000 and meta['variant']==r['variant'] and meta['loop_s']==float(r['loop_s'])
    assert meta['props']['DeviceName']=='Apple M2 Pro' and meta['props']['Precision']=='single'
for k in ('wall_s','loop_s'):
    def values(name):
        a=[r for r in data if r['variant']==name]
        assert [int(r['round']) for r in a]==list(range(6))
        return np.array([float(r[k]) for r in a])
    for a,b in [(v,v+'-motion'),(v,v+'-rank'),(v,new),('stock',new),(v+'-rank',new)]:
        delta=100*(1-values(b)/values(a))
        print(k,a,b,np.median(delta),'% wins',sum(delta>0))
with tempfile.TemporaryDirectory() as d:
    for p in base.glob('*'):
        if p.name.startswith(('events_','flags_')) or p.name=='system.json':
            (Path(d)/p.name).symlink_to(p)
    subprocess.run([sys.executable,gpu/'src/profile.py'],cwd=d,check=True)
    for key in ('memory','module','kernel','arrays','clocks'):
        assert rows(key,Path(d))==rows(key)

for seed in ('101','202'):
    with np.load(base/f'initial_{seed}.npz') as start:
        control=rows(f'ns_{v}_{seed}',gpu/'results/v1')
        for k in ('x','v'):
            assert hashlib.sha256(start[k].tobytes()).hexdigest()==control[0][k]
        digest=hashlib.sha256(start['x'].tobytes()+start['v'].tobytes()).hexdigest()
    for name in (v,new):
        short=rows(f'stability_{seed}_{name}')
        result=next(r for r in rows('stability') if r['seed']==seed and r['variant']==name)
        assert len(short)==201 and short[0]['xv_sha256']==digest==result['start_sha256']
        slope=np.polyfit(np.arange(201)*.0005,[float(r['total_kJ_mol']) for r in short],1)[0]
        assert np.isclose(slope,float(result['slope_kJ_mol_ns']))
    trajectory=rows(f'ns_stability_{seed}_{new}')
    assert len(trajectory)==len(control)==2001 and trajectory[0]['xv_sha256']==digest
    assert [float(r['ps']) for r in trajectory]==list(np.arange(2001)*.5)
    for records,k in ((control,'total'),(trajectory,'total_kJ_mol')):
        energy=np.array([float(r[k]) for r in records])
        t=np.arange(len(energy))*.0005
        line=np.polyfit(t,energy,1)
        assert np.isfinite(line).all()
        print(seed,k,'slope, residual RMS',line[0],np.std(energy-np.polyval(line,t)))
    print(seed,'peak constraint error nm',max(float(r['max_constraint_nm']) for r in trajectory))
print('Motion checks passed')
