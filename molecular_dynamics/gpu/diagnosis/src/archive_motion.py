"""Archive one fresh run without changing the prior results."""
from pathlib import Path
import gzip
import shutil
import sys

dst=Path(sys.argv[1])
dst.mkdir()
for pattern in ['host.txt','system.json','events_*.json','flags_*.json','motion_bench.csv',
                'clocks.csv','kernel.csv','module.csv','memory.csv','arrays.csv',
                'audit.csv','tiles.csv','device.csv','replay.csv','predict.csv','rigid.csv','motion.npz',
                'stability*.csv','initial_*.npz']:
    for p in Path().glob(pattern):
        shutil.copyfile(p,dst/p.name)
for p in Path('ns').glob('stability_*.csv'):
    shutil.copyfile(p,dst/('ns_'+p.name))
for pattern in ['events_*.log','flags_*.log']:
    for p in Path().glob(pattern):
        (dst/(p.name+'.gz')).write_bytes(gzip.compress(p.read_bytes(),mtime=0))
with gzip.open(dst/'motion_bench.txt.gz','wt') as f:
    for p in sorted(Path('motion_bench').glob('r*')):
        f.write('\n--- '+p.name+' ---\n'+p.read_text())
