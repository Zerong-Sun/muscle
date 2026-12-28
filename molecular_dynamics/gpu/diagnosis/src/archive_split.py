"""Freeze measured runs without replacing an earlier archive."""
import gzip
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile

import numpy as np

from split_report import STAGES, MAIN, read, summarize

dst = Path(sys.argv[1])
dst.mkdir()
gpu = Path(__file__).resolve().parents[2]
for name in ('host.txt','system.json','tiles.csv','audit.csv','force_pairs.csv',
             'long.log','module.csv','kernel.csv','memory.csv','clocks.csv','arrays.csv',
             'pair_v2.csv','pair_far8.csv','pair_wide.csv','interleave.csv'):
    shutil.copyfile(name,dst/name)
for seed in (101,202):
    src = Path(f'stability_{seed}_{MAIN}.csv')
    shutil.copyfile(src,dst/src)
# Deduplicate byte-identical 21-frame force tensors, keeping each energy series.
tensors = {}
for name in ['reference', *sorted({r['variant'] for r in read('audit.csv')})]:
    with np.load(name+'.npz') as raw:
        f = raw['force']
        key = hashlib.sha256(f.tobytes()).hexdigest()
        tensors['force_'+key] = f
        tensors['key_'+name] = key
        tensors['energy_'+name] = raw['energy']
np.savez_compressed(dst/'frames.npz', **tensors)
for name in ('events','flags'):
    for p in Path('.').glob(name+'_*.json'):
        shutil.copyfile(p,dst/p.name)
        log = p.with_suffix('.log')
        (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))
for stage in STAGES:
    shutil.copyfile(stage+'.csv',dst/(stage+'.csv'))
    with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(Path(stage).glob('r*')):
            z.write(p,p.name)
summarize(dst,dst)
with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
    for folder in (gpu/'src',gpu/'diagnosis/src'):
        for p in sorted(folder.iterdir()):
            if p.is_file():
                z.write(p,p.relative_to(gpu))
    z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
    for f in ['dual','far8','far8wide','far8mask']:
        z.write('gen/'+f+'.cl')
with (dst/'SHA256SUMS').open('x') as f:
    for p in sorted(dst.iterdir()):
        if p.name!='SHA256SUMS':
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)
