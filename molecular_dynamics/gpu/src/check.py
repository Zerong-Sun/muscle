"""Offline consistency, controls, archive integrity and independent recomputation."""
from pathlib import Path
import csv,sys,subprocess,gzip,shutil,tempfile,json,hashlib,re
import numpy as np
from xml.etree import ElementTree
src=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else src.parent/'results/v1'
for script in src.glob('*.sh'):subprocess.run(['sh','-n',script],check=True)
for script in src.glob('*.py'):compile(script.read_text(),str(script),'exec')
def rows(p):
    with (base/(p+'.csv')).open() as f:return list(csv.DictReader(f))
def verify_meta(p):
    m=json.loads(p.read_text())
    assert m['props']['DeviceName']=='Apple M2 Pro' and m['props']['Precision']=='single'
    assert m['props']['UseCpuPme']=='false' and m['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
    assert m['loop_s']>0 and m['interval']==250
    a=rows(p.stem)
    assert [int(r['step']) for r in a]==list(range(0,m['steps']+1,250))
    assert all(abs(float(r['potential'])+float(r['kinetic'])-float(r['total']))<1e-7 for r in a)
    return m
for p in base.glob('*.json'):
    if p.name!='system.json':verify_meta(p)
fast='wg128-narrow-dual-wide'
for v in ['stock',fast,fast+'-center']:
    for seed in (101,202):
        p=base/f'ns_{v}_{seed}.json'
        m=verify_meta(p)
        assert (m['variant'],m['seed'],m['steps'])==(v,seed,500000)
        assert all(re.fullmatch('[0-9a-f]{64}',r[k]) for r in rows(p.stem) for k in ('x','v','f'))
        init=np.load(base/(p.stem+'.frames.npz'))['x'][0]
        delta=init-np.load(base/'ns_stock_101.frames.npz')['x'][0]
        assert not delta[:584].any()
        if v.endswith('-center'):
            assert abs(delta).max()<=1e-6
        else:assert not delta.any()
matched=rows('matched')
assert len(matched)==3 and len({(r['x_sha256'],r['v_sha256']) for r in matched})==1
for row in matched:
    t,y=np.loadtxt(base/('matched_'+row['variant']+'.csv'),skiprows=1,delimiter=',',unpack=True)
    assert len(t)==101 and np.isclose(np.polyfit(t/1000,y,1)[0],float(row['slope_kJ_mol_ns']))
assert len(rows('drift'))==78 and len(rows('geometry'))==126
assert len(rows('tiles'))==36 and all(r['missed']==r['duplicate']==r['duplicate_slots']=='0' for r in rows('tiles'))
assert len(rows('audit'))==273 and len(rows('accuracy'))==13
assert len(rows('sensitivity'))==6
for row in rows('sensitivity'):
    t,y=np.loadtxt(base/('pilot_'+row['variant']+'.csv'),skiprows=1,delimiter=',',usecols=(1,4),unpack=True)
    assert np.isclose(np.polyfit(t/1000,y,1)[0],float(row['slope_kJ_mol_ns']))
assert len(rows('clocks'))==10
for r in rows('clocks'):
    assert abs(float(r['inferred_ns_tick'])/float(r['ns_tick'])-1)<.02
    assert int(r['n'])==1000 and float(r['coverage_pct'])<=100
    assert np.isclose(sum(float(t['share_pct']) for t in rows('module') if t['variant']==r['variant']),100)
for stage,n,rounds,steps in [('screen',15,4,1000),('combine',10,4,1500),('confirm',5,8,3000),('follow',3,8,5000)]:
    data=rows(stage)
    assert len(data)==n*rounds
    raw=gzip.decompress((base/(stage+'.txt.gz')).read_bytes()).decode()
    logs=dict(re.findall(r'\n--- (r[^\n]+) ---\n(.*?)(?=\n--- |\Z)',raw,re.S))
    assert len(logs)==3*n*(rounds+1)
    for i in range(rounds):
        group=[r for r in data if int(r['round'])==i]
        assert len(set(r['variant'] for r in group))==n
        for r in group:
            name='r'+str(i)+'_'+r['variant']
            m=json.loads(logs[name+'.json'])
            assert m['variant']==r['variant'] and int(r['steps'])==m['steps']==steps
            assert 0<float(r['loop_s'])==m['loop_s']<float(r['wall_s'])
            assert int(re.search(r'(\d+)\s+maximum resident set size',logs[name+'.log'])[1])==float(r['rss_MiB'])*2**20
ElementTree.parse(base/'energy.svg')
with tempfile.TemporaryDirectory() as d:
    dest=Path(d)/'offline'
    shutil.copytree(base,dest)
    for p in ('profile','report','geometry','summary','plot'):
        subprocess.run([sys.executable,str(src/(p+'.py'))],cwd=dest,check=True)
    for name in 'memory arrays clocks kernel module paired accuracy drift geometry cross long_summary energy'.split():
        file=name+('.svg' if name=='energy' else '.csv')
        assert (dest/file).read_bytes()==(base/file).read_bytes(),file
print('OK: 164 timed runs, 10 device traces, 36 list checks, 273 direct comparisons, 6 x 1 ns, 126 coordinate frames, 12 rebuilt outputs')
