"""Offline validation. Neither OpenMM nor the compiled plugins are required."""
from pathlib import Path
import shutil,subprocess,sys,csv,tempfile,ast
import numpy as np
src=Path(__file__).resolve().parent
d=src.parent/'results/v1'
for script in src.glob('*.sh'):subprocess.run(['sh','-n',script],check=True)
for script in src.glob('*.py'):ast.parse(script.read_text())
def rows(name):
    with (d/(name+'.csv')).open() as f:return list(csv.DictReader(f))
for file,n in {'bench':25,'ablate':16,'trace':1228,'stages':168,'replay':248,'pairs':6,'isolate':3,'drift':6}.items():
    assert len(rows(file))==n,file
for source,prefix,length in [('bench','short',11),('ablate','part',6)]:
    for r in rows(source):
        a=np.loadtxt(d/(prefix+'_'+r['label']+'_'+r['round']+'.csv'),delimiter=',',skiprows=1)
        assert len(a)==length and np.isfinite(a).all()
        assert 0<float(r['loop_s'])<float(r['wall_s'])
for label in ('indexed','strict','thin','dual','shells','allbins'):
    a=rows('audit_'+label)
    assert len(a)==100 and sum(bool(r['max_boundary_nm']) for r in a)==17
    assert all(r['duplicates']==r['missing_vs_indexed']==r['extra_vs_indexed']=='0' for r in a)
    assert max(float(r['max_boundary_nm'] or 0) for r in a)<1e-6
for seed in (101,202,303):
    energies=[]
    for name in ('indexed','shells'):
        raw=np.loadtxt(d/f'long_{name}_{seed}.csv',delimiter=',',skiprows=1)
        assert len(raw)==501 and np.isfinite(raw).all()
        assert np.max(abs(raw[:,2]+raw[:,3]-raw[:,4]))<1e-7
        energies.append(raw[0,-1])
    assert abs(energies[0]-energies[1])<.1,energies
assert sum(int(r['groups']) for r in rows('masks'))==1204785
with tempfile.TemporaryDirectory() as temp:
    copy=Path(temp)/'run'
    shutil.copytree(d,copy)
    names=['breakdown','ordering','performance','pairs','lists','drift','paired']
    for name in names:(copy/(name+'.csv')).unlink()
    subprocess.run([sys.executable,src/'report.py',copy],check=True)
    for name in names:
        f=name+'.csv'
        assert (copy/f).read_bytes()==(d/f).read_bytes(),f
print("screening v1 OK: 41 timing runs, 6 stability runs, 600 frame audits, 7 rebuilt tables")
