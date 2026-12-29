"""Package original traces, compact identical arrays losslessly, and rebuild summaries."""
from hashlib import sha256
from pathlib import Path
import shutil
import sys
import zipfile
import numpy as np
from model import HERE, ROOT, OPTIONS, FINAL
from stats14 import STAGES, summarize
from runmesh import verify

TABLES=['module.csv','kernel.csv','clocks.csv','arrays.csv','memory.csv']


def samples(dest):
    values={}
    with zipfile.ZipFile(dest/'sample_logs.zip','x',zipfile.ZIP_DEFLATED) as z:
        for arm,shape in OPTIONS.items():
            src=Path('sample')/arm
            verify(src.with_suffix('.log'),arm)
            z.write(src.with_suffix('.log'))
            with np.load(src.with_suffix('.npz')) as data:
                for key in ('F','E','R','U'):
                    name=key+(arm if key=='E' else '_'.join(map(str,shape)))
                    a=data[key]
                    if name in values:
                        assert np.array_equal(values[name],a),name
                    else:
                        b=a.astype(np.float32)
                        values[name]=b if np.array_equal(b,a) else a
    with (dest/'samples.npz').open('xb') as f:
        np.savez_compressed(f,**values)


def traces(dest):
    with zipfile.ZipFile(dest/'events.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (Path('.'),Path('repeat_trace')):
            d=dest/folder
            d.mkdir(exist_ok=True)
            for name in TABLES:
                shutil.copy(folder/name,d/name)
            for pattern in ('events_*','flags_*','profile.py','system.json'):
                for p in sorted(folder.glob(pattern)):
                    z.write(p)


def archive(dest):
    dest.mkdir(parents=True,exist_ok=True)
    if any(dest.iterdir()):
        raise FileExistsError(dest)
    for name in ('host.txt','system.json','constraints.csv','held.npz','truth.npz'):
        shutil.copy(name,dest/name)
    for pattern in ('*.log','gate_*.csv','pre_*.csv','long_V12_101.csv','eval_*.npz','paths_*.csv','ns_*.csv','V14*ps.csv','V14*ps.json'):
        for p in sorted(Path('.').glob(pattern)):
            if not p.name.startswith(('events_','flags_','v13verify')):
                shutil.copy(p,dest/p.name)
    with zipfile.ZipFile(dest/'timed.zip','x',zipfile.ZIP_DEFLATED) as z:
        for stage in STAGES:
            shutil.copy(stage+'.csv',dest/(stage+'.csv'))
            for p in sorted(Path(stage).iterdir()):
                z.write(p)
    shutil.copytree("readback",dest/"readback")
    samples(dest)
    traces(dest)
    with zipfile.ZipFile(dest/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in [HERE,ROOT/'v13',ROOT.parent/'src']:
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    z.write(p,p.relative_to(ROOT.parent))
        for p in sorted(Path('.').glob('driver_*.py')):
            z.write(p,'drivers/'+p.name)
        for p in [ROOT/'src/trace_origin.py',ROOT.parent.parent/'database/v12/probe.py']:
            z.write(p,'shared/'+p.name)
    with (dest/'build.sha256').open('x') as f:
        for pattern in ('v13.cpp','gen/*.cpp','gen/*.h','*plugin/*.dylib','probe/*plugin/*.dylib','initial_*.npz'):
            for p in sorted(Path('.').glob(pattern)):
                f.write(f'{sha256(p.read_bytes()).hexdigest()}  {p}\n')
    summarize(dest,dest)
    from chart import render
    render(dest,dest)
    with (dest/'SHA256SUMS').open('x') as f:
        for p in sorted(dest.rglob('*')):
            if p.is_file() and p.name!='SHA256SUMS':
                f.write(f'{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(dest)}\n')


if __name__=='__main__':
    archive(Path(sys.argv[1]))
