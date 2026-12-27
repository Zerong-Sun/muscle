"""Collect results and both positive and negative controls in a fresh directory."""
import gzip
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile
from ledger import write_ledger

dst=Path(sys.argv[1])
dst.mkdir()
gpu=Path(__file__).resolve().parents[2]
for name in ('host.txt','system.json','halves.csv','halves.txt','tiles.csv','audit.csv',
             'force_pairs.csv','equivalence.csv','halves_coverage.csv','module.csv','kernel.csv',
             'memory.csv','clocks.csv','arrays.csv','cuts.csv','levels.csv'):
    shutil.copyfile(name,dst/name)
for stem in ('events','flags'):
    for p in Path('.').glob(stem+'_*.json'):
        shutil.copyfile(p,dst/p.name)
        log=p.with_suffix('.log')
        (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))

def bundle(stage):
    with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(Path(stage).glob('r*')):
            z.write(p,p.name)

bundle('halves')
shutil.copyfile('holdout.csv',dst/'holdout.csv')
bundle('holdout')
shutil.copyfile('repeat.csv',dst/'repeat.csv')
bundle('repeat')
# If present, retain both short pilot runs separately from formal measurements.
for stage in ('trial','check'):
    if Path(stage+'.csv').exists():
        shutil.copyfile(stage+'.csv',dst/(stage+'.csv'))
        bundle(stage)
if Path('pilot/module.csv').exists():
    with zipfile.ZipFile(dst/'trial_profile.zip','x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(Path('pilot').glob('*')):
            if p.suffix in ('.log','.csv','.json') and p.name!='trial.csv':
                z.write(p,p.name)
write_ledger(dst,dst)
with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
    for folder in (gpu/'src',gpu/'diagnosis/src'):
        for p in sorted(folder.iterdir()):
            if p.is_file():
                z.write(p,p.relative_to(gpu))
with (dst/'SHA256SUMS').open('x') as f:
    for p in sorted(dst.iterdir()):
        if p.name!='SHA256SUMS':
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)
