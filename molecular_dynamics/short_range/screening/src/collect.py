"""Copy portable evidence only. Do not publish time spent on concurrent stability jobs."""
import csv,shutil,sys
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]); d.mkdir(parents=True,exist_ok=True)
for pattern in ('short*.csv','part*.csv','audit*.csv','isolate.csv','long*.csv','bench.csv','ablate.csv'):
    for name in Path('archive').glob(pattern):
        shutil.copyfile(name,d/name.name)
for source,target in [('micro/ommdata/times.csv','stages.csv'),('micro/replay.csv','replay.csv')]:
    shutil.copyfile(source,d/target)
bits=np.fromfile('micro/screen.bits',dtype='u1')
with (d/'masks.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['mask','groups'])
    w.writerows(enumerate(np.bincount(bits,minlength=16)))
with (d/'trace.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('name call outer_refresh inner_refresh outer_groups stored_groups visited active valid'.split())
    for label,file in [('dual04','trace0.04.log'),('dual07','trace0.07.log'),('dual10','trace0.10.log'),('shells','bins.log')]:
        calls=[x for x in Path(file).read_text().splitlines() if x.startswith('TRACE,')]
        for i,line in enumerate(calls): w.writerow([label,i,*line.split(',')[1:]])
