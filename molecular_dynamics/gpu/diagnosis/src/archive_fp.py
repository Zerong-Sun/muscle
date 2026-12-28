"""Snapshot the V9 search, literal GPU replays, timings and all new 1 ns traces."""
import gzip
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile

from archive_rounds import pack_frames
from fp_report import NAMES, BATCHES, summarize
from long_fp import simulations, SEEDS


def archive(dst):
    dst.mkdir()
    trial=Path('trial')
    raw=[Path(n) for n in ('host.txt','system.json','controls.log','fp7.json','search.csv',
                           'candidates.npy','holdout.npz','dense.csv')]
    raw.extend(Path(f'initial_{seed}.npz') for seed in SEEDS[2:])
    for mode,folder in [('controls',Path('.')),('test',trial)]:
        raw.extend(folder/f'stability_{seed}_{v}.csv' for seed,v in simulations(mode))
    raw.extend(trial/n for n in ('long.log','tiles.csv','audit.csv','clocks.csv','arrays.csv',
                                  'module.csv','kernel.csv','memory.csv','interleave_V2.csv','interleave_V8.csv'))
    for v in NAMES:
        for sweep in ('pair','broad'):
            raw.append(trial/(sweep+'_'+v+'.csv'))
        for kind in ('events','flags'):
            p=trial/(kind+'_'+v+'.json')
            raw.append(p)
            log=p.with_suffix('.log')
            (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))
    for stage in BATCHES:
        raw.append(trial/(stage+'.csv'))
        with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
            for p in sorted((trial/stage).glob('r*')):
                z.write(p,p.name)
    for p in raw:
        shutil.copyfile(p,dst/p.name)
    pack_frames(dst,NAMES,trial)
    summarize(dst,dst)
    assert (dst/'holdout.csv').read_bytes()==Path('holdout.csv').read_bytes()
    gpu=Path(__file__).resolve().parents[2]
    with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (gpu/'src',gpu/'diagnosis/src'):
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    z.write(p,p.relative_to(gpu))
        z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
        for name in ['dual','even7','fp7']:
            p=trial/'gen'/(name+'.cl')
            if name!='fp7':
                assert p.read_bytes()==(Path('baseline')/p.name).read_bytes()
            z.write(p,'gen/'+p.name)
        for p in sorted(Path('.').glob('*.cl')):
            z.write(p,p.name)
    with (dst/'SHA256SUMS').open('x') as out:
        for p in sorted(dst.iterdir()):
            if p.name!='SHA256SUMS':
                print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=out)


if __name__=='__main__':
    archive(Path(sys.argv[1]))
