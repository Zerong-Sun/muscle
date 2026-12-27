"""Collect the raw measurements and tabulations. Never replace another run."""
from pathlib import Path
import gzip,sys,shutil
dst=Path(sys.argv[1]); dst.mkdir(exist_ok=False,parents=True)
for pattern in ['system.json','ns_*.frames.npz','ns_*.json','ns_*.log','ns_*.csv','constraints.csv','sensitivity.csv','pilot_*.csv','pilot_*.json','events_*.json','flags_*.json','events_*.csv','flags_*.csv','screen.csv','combine.csv','confirm.csv','follow.csv','audit.csv','tiles.csv','*.summary','geometry.csv','drift.csv','kernel.csv','module.csv','clocks.csv','memory.csv','arrays.csv','paired.csv','accuracy.csv','host.txt','matched*.csv','shared.npz','long_summary.csv','cross.csv']:
    for p in Path().glob(pattern):shutil.copyfile(p,dst/p.name)
for pattern in ['events_*.log','flags_*.log']:
    for p in Path().glob(pattern):
        (dst/(p.name+'.gz')).write_bytes(gzip.compress(p.read_bytes(),mtime=0))
for stage in ['screen','combine','confirm','follow']:
    with gzip.open(dst/(stage+'.txt.gz'),'wt') as f:
        for p in sorted(Path(stage).glob('r*')):
            f.write('\n--- '+p.name+' ---\n'+p.read_text())
