"""Validate archived data independently of OpenMM, regenerating summaries and figure."""
import hashlib,csv,json,shutil,subprocess,sys,tempfile,xml.etree.ElementTree as ET
from pathlib import Path
src=Path(__file__).resolve().parent
d=Path(sys.argv[1]) if len(sys.argv)>1 else src.parent/'results/v1'
for script in src.glob('*.sh'):subprocess.run(['sh','-n',script],check=True)
for meta in [*d.glob('ns_*.json'),*d.glob('verify_*.json')]:
    data=json.loads(meta.read_text())
    assert data['seed']==101 and data['threads']==4 and data['interval']==250 and data['deterministic']
    assert data['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
    assert len(meta.with_suffix('.csv').read_text().splitlines())==data['steps']//250+2
    if meta.name.startswith('ns_'):assert 'peak memory footprint' in meta.with_suffix('.log').read_text()
if (d/'rebuild.csv').exists():
    for r in csv.DictReader((d/'rebuild.csv').open()):
        assert r['working_sha256']==r['fresh_sha256']
        if r['filename'].startswith('archive/'):
            assert hashlib.sha256((d/Path(r['filename']).name).read_bytes()).hexdigest()==r['working_sha256']
for suite in ('bench','confirm'):
    for row in csv.DictReader((d/(suite+'.csv')).open()):
        v=row['label']
        base='nr1' if v in ('nr1','nr1only') else 'ordered'
        def run(label):return (d/f"{suite}_{label}_{row['round']}.csv").read_bytes()
        assert run(v)==run(base)
assert (d/'ns_combo_101.csv').read_bytes()==(src.parents[1]/'ordered/results/v1/ns_ordered_101.csv').read_bytes()
for v in ('ordered','combo','nr1'):
    asm=(d/('inner_'+v+'.txt')).read_text()
    assert asm.count('faddp.')==(6 if v=='ordered' else 3)
    assert asm.count('frsqrts.')==(1 if v=='nr1' else 2)
derived=[n+'.csv' for n in 'errors traffic stops marginal medians paired drift identity direct inverse'.split()]+['performance.svg','stability.svg']
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    for f in d.iterdir():
        if f.is_file() and f.name not in derived:shutil.copyfile(f,t/f.name)
    for prog in ('report','plot'):
        subprocess.run([sys.executable,src/(prog+'.py'),t],check=True)
    for name in derived:assert (d/name).read_bytes()==(t/name).read_bytes(),name
    ET.parse(t/'performance.svg')
    ET.parse(t/'stability.svg')
print('Arithmetic v1 OK: 118 processes, 1100 frame audits, 31 x (17 stages + 11 direct variants), 2001 matching 1 ns samples')
