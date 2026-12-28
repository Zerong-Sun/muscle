"""V7 raw timing, device events, scans, trajectories, summaries and code."""
import gzip
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile

import numpy as np

from round_report import STAGES, NAMES, V6, summarize


def copy(name):
    p = Path(name)
    shutil.copyfile(p, dst/p.name)


def pack_frames(destination, variants, folder=Path(".")):
    # Never duplicate previous raw tensors. Each reference is a SHA-256
    # over the full 21-frame force array. Always store the new energy data.
    store = {}
    with np.load(V6/'frames.npz') as previous:
        for name in ['reference', 'stock', 'repeat', *variants]:
            with np.load(folder/(name+'.npz')) as raw:
                force = raw['force']
                key = hashlib.sha256(force.tobytes()).hexdigest()
                if 'force_'+key not in previous:
                    store['force_'+key] = force
                store['key_'+name] = key
                store['energy_'+name] = raw['energy']
    np.savez_compressed(destination/'frames.npz', **store)


def archive():
    dst.mkdir()
    for name in ('host.txt','system.json','tiles.csv','rounds.csv','trace.csv','stress.csv','audit.csv','long.log',
                 'module.csv','kernel.csv','memory.csv','clocks.csv','arrays.csv'):
        copy(name)
    for seed in (101,202):
        for v in NAMES[3:]:
            copy(f'stability_{seed}_{v}.csv')
    for v in NAMES:
        for name in ('pair','history'):
            copy(f'{name}_{v}.csv')
        for kind in ('events','flags'):
            p = Path(kind+'_'+v+'.json')
            copy(p)
            log = p.with_suffix('.log')
            (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))
    for stage in STAGES:
        copy(stage+'.csv')
        with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(Path(stage).glob('r*')):
                z.write(p,p.name)
    pack_frames(dst,NAMES)
    summarize(dst,dst)
    gpu = Path(__file__).resolve().parents[2]
    with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (gpu/'src',gpu/'diagnosis/src'):
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    z.write(p,p.relative_to(gpu))
        z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
        for name in ['dual','far8wide']:
            z.write('gen/'+name+'.cl')
    with (dst/'SHA256SUMS').open('x') as out:
        for p in sorted(dst.iterdir()):
            if p.name!='SHA256SUMS':
                print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=out)


if __name__=='__main__':
    dst = Path(sys.argv[1])
    archive()
