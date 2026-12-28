"""Collect all arms of the V12 study without modifying the measurement directory."""
from hashlib import sha256
from pathlib import Path
import sys
import zipfile
import numpy as np

from archive_energy import measurements
from archive_rounds import pack_frames
from precision_report import NEW, SEEDS, PILOT, CHOSEN, FACTOR, SHORT, TRIALS, ROTOR, WATER, PROTEIN, path, summarize
from bench_precision import NAMES, LABEL, BATCHES, REFS, V11, V12
from precision_plot import plot

R=Path('refine')
F=Path('forces')
S=Path('sync')
T=Path('test')


def pack_readback(dst):
    with np.load(R/'sample.npz') as data:
        store={'coord':data['coord']}
    for arm in ('reference',*TRIALS):
        with np.load(R/f'read_{arm}.npz') as f:
            for kind in ('high','full'):
                arr=f[kind]
                key=sha256(arr.tobytes()).hexdigest()
                store[key]=arr
                store[arm+'_'+kind]=key
                store[arm+'_energy_'+kind]=f['energy_'+kind]
    np.savez_compressed(dst/'readings.npz',**store)


def steps(dst):
    with zipfile.ZipFile(dst/'steps.zip','x',zipfile.ZIP_DEFLATED) as z:
        def add(folder,name):
            z.write(folder/name,name)
        for arm in ROTOR:
            add(Path('.') if arm=='bond100' else S if arm in ('tight','sync') else R,f'rotor_{arm}.csv')
        for arm in PROTEIN:
            add(R if arm=='close' else F,f'work_{arm}.csv')
        for arm in WATER:
            add(S if arm in ('bond100','sync') else R,f'water_{arm}.csv')
        for folder in [Path('.'),T,F,S,R]:
            for p in sorted(folder.glob('*.log')):
                if p.name in ('rotor.log','water.log','work.log','closework.log','fullwater.log','replay.log','smoke.log'):
                    z.write(p,'logs/'+p.as_posix())
        for p in sorted(F.glob('smoke_*.csv')):
            z.write(p,p.name)
        # First implementation recorded only the first eight columns. Preserve
        # its raw run and code as well as the expanded repeat when available.
        if (F/'water_bond100.csv').exists():
            z.write(F/'water_bond100.csv','pilot/water_bond100.csv')
            z.write(S/'preliminary.py','pilot/water_precision.py')


def archive(dst):
    dst.mkdir()
    files=[Path(n) for n in ('control.log','host.txt','mass.csv','constraints.csv','system.json')]
    for s in NEW:
        files.extend([Path(f'initial_{s}.npz'),Path(f'extra_bond100_{s}.csv')])
    for arm in SHORT:
        folder=T if arm=='tight' else S if arm=='sync' else F
        files.extend(folder/f'screen_{arm}_{s}.csv' for s in PILOT)
    files.extend((T/'tight.log',F/'sweep.log',S/'sync.log'))
    files.extend(path(R,s,CHOSEN) for s in SEEDS)
    files.extend(path(R,s,arm) for arm in FACTOR for s in PILOT)
    files.extend(R/n for n in ('confirm0.log','confirm1.log','compare0.log','compare1.log','timing_host.txt',
                                'tiles.csv','audit.csv','arrays.csv','clocks.csv','kernel.csv','module.csv','memory.csv'))
    files.extend(R/f'alternate_{LABEL[v]}.csv' for v in REFS)
    files.extend(R/f'{kind}_{v}.csv' for v in [V11,V12] for kind in ('pair','broad'))
    measurements(dst,R,files,NAMES,BATCHES)
    pack_frames(dst,NAMES,R)
    steps(dst)
    pack_readback(dst)
    summarize(dst,dst)
    (dst/'drift.svg').write_text(plot(dst))
    gpu=Path(__file__).resolve().parents[2]
    with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (gpu/'src',gpu/'diagnosis/src'):
            for f in sorted(folder.iterdir()):
                if f.is_file():
                    z.write(f,f.relative_to(gpu))
        z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
        for name in ('fp7.cl','dual.cl'):
            p=R/'gen'/name
            assert all(p.read_bytes()==(q/'gen'/name).read_bytes() for q in (Path('.'),F,S,T))
            z.write(p,'gen/'+name)
        for folder,label in [(Path('.'),'controls'),(T,'tight'),(F,'forces'),(S,'sync')]:
            paths=sorted((folder/'gen').glob('*.cpp'))
            z.writestr(f'build/{label}.sha256',''.join(f'{sha256(p.read_bytes()).hexdigest()}  gen/{p.name}\n' for p in paths))
    with (dst/'SHA256SUMS').open('x') as f:
        for p in sorted(dst.iterdir()):
            if p.name!='SHA256SUMS':
                print(sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=f)


if __name__=='__main__':
    archive(Path(sys.argv[1]))
