"""Recompute all summaries from the raw records and verify continuity across experiments."""
from pathlib import Path
import hashlib,tempfile,subprocess,sys,shutil,json,csv,xml.etree.ElementTree as ET
from fit import variants
src=Path(__file__).resolve().parent
d=Path(sys.argv[1]) if len(sys.argv)>1 else src.parent/'results/v1'
def rows(name):
    with (d/(name+'.csv')).open() as f:return list(csv.DictReader(f))
if (d/'rebuild.csv').exists():
    for r in rows('rebuild'):
        assert r['initial_sha256']==r['fresh_sha256']
        f=d/Path(r['name']).name
        if not f.exists() and f.name=='tabledual_math.h':
            assert r['fresh_sha256']==hashlib.sha256(b'').hexdigest()
        else:assert r['fresh_sha256']==hashlib.sha256(f.read_bytes()).hexdigest(),f
for script in src.glob('*.sh'):subprocess.run(['sh','-n',script],check=True)
for v in ['combo',*variants,'hybrid']:
    for tag in ['verify_'+v]+(['ns_'+v+'_101'] if v in ('dual','joint','compact','ratio','hybrid') else []):
        m=json.loads((d/(tag+'.json')).read_text())
        assert m['seed']==101 and m['interval']==250 and m['variant']==v and m['threads']==4 and m['deterministic']
        assert m['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
        assert m['steps']==(1000 if tag.startswith('verify') else 500000)
        assert len(rows(tag))==m['steps']//250+1
        if tag.startswith('ns_'):assert 'peak memory footprint' in (d/(tag+'.log')).read_text()
    asm=(d/('loop_'+v+'.txt')).read_text()
    rec=next(r for r in rows('isa') if r['variant']==v and r['pbc']=='2')
    assert asm.count('fmla.')==int(rec['fmla']) and asm.count('frsqrts.')==2
    if v not in ('combo','tabledual'):assert 'scale_'+v in (d/(v+'_math.h')).read_text()
for h,a,b in zip(rows('audit_hybrid'),rows('audit_ratio'),rows('audit_joint'),strict=True):
    assert h['force_sha256']==a['force_sha256'] and h['energy_sha256']==b['energy_sha256']
for v in ['combo','joint','compact','tight']:
    replay=rows('separation_'+v)
    assert [int(r['step']) for r in replay]==[0,1,2,5,10,20,50,100,150,200,250,500,750,1000]
    for x in replay:
        step=int(x['step'])
        if step%250==0:
            y=rows('verify_'+v)[step//250]
            assert all(x[k]==y[k] for k in x if k.endswith('sha256'))
assert rows('separation_joint')==rows('separation_tight')
derived=[n+'.csv' for n in 'audit consistency traffic micro medians paired drift identity same_positions'.split()]+['tradeoffs.svg','stability.svg']
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    for p in d.iterdir():
        if p.is_file() and p.name not in derived:shutil.copyfile(p,t/p.name)
    for prog in ('report','plot'):
        subprocess.run([sys.executable,src/(prog+'.py'),t],check=True)
    for name in derived:
        assert (d/name).read_bytes()==(t/name).read_bytes(),name
        if name.endswith('.svg'):ET.parse(t/name)
    (t/"archive").mkdir()
    subprocess.run([sys.executable,src/'fit.py','--math-only'],cwd=t,check=True)
    subprocess.run([sys.executable,src/'hybrid.py','--math-only'],cwd=t,check=True)
    assert (d/'coefficients.csv').read_bytes()==(t/'archive/coefficients.csv').read_bytes()
    for h in d.glob('*_math.h'):assert h.read_bytes()==(t/h.name).read_bytes(),h.name
print('Ewald v1 OK: 19 configurations, 212 processes, 100 shared frames, 5 new 1 ns runs, 2,001 samples per run')
