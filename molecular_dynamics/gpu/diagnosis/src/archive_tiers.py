"""Keep raw pilots, controls, interrupted timing regimes, code and summaries."""
from pathlib import Path
import gzip
import hashlib
import shutil
import sys
import zipfile
from tier_tables import stages,summarize

dst=Path(sys.argv[1])
dst.mkdir()
gpu=Path(__file__).resolve().parents[2]
for name in ('host.txt','system.json','tiles.csv','audit.csv','force_pairs.csv','identity.csv',
             'tier_coverage.csv','medium_coverage.csv','module.csv','kernel.csv','memory.csv','clocks.csv','arrays.csv',
             'deltas.csv','local.csv','decode.csv','encode.csv'):
    shutil.copyfile(name,dst/name)
for stem in ('events','flags'):
    for p in Path('.').glob(stem+'_*.json'):
        shutil.copyfile(p,dst/p.name)
        log=p.with_suffix('.log')
        (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))
for stage in stages:
    shutil.copyfile(stage+'.csv',dst/(stage+'.csv'))
    with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(Path(stage).glob('r*')):
            z.write(p,p.name)
summarize(dst,dst)
with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
    for folder in (gpu/'src',gpu/'diagnosis/src'):
        for p in sorted(folder.iterdir()):
            if p.is_file():z.write(p,p.relative_to(gpu))
with (dst/'SHA256SUMS').open('x') as f:
    for p in sorted(dst.iterdir()):
        if p.name!='SHA256SUMS':
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)
