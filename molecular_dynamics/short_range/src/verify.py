"""Offline validation of v1 aggregates, data counts and paired runs."""
import csv,sys,shutil,tempfile,subprocess
from pathlib import Path
import numpy as np
src=Path(__file__).resolve().parent
d=src.parent/'results/v1'
def read(f):
    with (d/f).open() as stream:return list(csv.DictReader(stream))
with tempfile.TemporaryDirectory() as tmp:
    copy=Path(tmp)/'audit'
    shutil.copytree(d,copy)
    subprocess.run([sys.executable,src/'summarize.py',copy],check=True)
    for key in ['quantiles','stages','bytes','profile']:
        f=key+'.csv'
        assert (d/f).read_bytes()==(copy/f).read_bytes(),f
for path in src.glob('*.sh'):subprocess.run(['sh','-n',path],check=True)
for name,n in [('times',399),('extra',126),('blocks',2217),('ab/runs',12),('md',12),('water',63)]:
    assert len(read(name+'.csv'))==n
for row in read('ab/runs.csv'):
    f=d/'ab'/(row['variant']+row['round']+'.xvg')
    data=np.loadtxt(f)
    assert np.allclose(data[:,0],np.arange(11)/10)
    assert abs(data[-1,1]-float(row['last_energy']))<1e-6
assert sum(int(r['samples']) for r in read('sample.csv'))==25990
assert all(r['force_calls']=='501' for r in read('md.csv'))
print('Short-range v1 OK')
