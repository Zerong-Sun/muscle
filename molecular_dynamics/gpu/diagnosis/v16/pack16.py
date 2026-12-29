"""Package only the named V16 experiment, retaining raw successes and failures."""
from hashlib import sha256
from pathlib import Path
import shutil
import sys
import zipfile
from tasks import ROOT
from panels16 import STAGES
from report16 import summarize

TABLES=['module.csv','kernel.csv','clocks.csv','arrays.csv','memory.csv']
HERE=Path(__file__).resolve().parent

def archive(dest):
    dest.mkdir(parents=True,exist_ok=True)
    if any(dest.iterdir()):
        raise FileExistsError(dest)
    for name in ('host.txt','system.json','constraints.csv','held.npz','truth.npz'):
        shutil.copy(name,dest/name)
    for pattern in ('*.log','test_*.csv','eval_*.npz','paths_*.csv','ns_*.csv','gate_*.csv','updates.csv','grid_*.npz','V16*ps.csv','V16*ps.json'):
        for p in sorted(Path('.').glob(pattern)):
            if not p.name.startswith(('events_','flags_','v13verify','pre_')):
                shutil.copy(p,dest/p.name)
    # Keep errors from the real run, remove machine-specific absolute paths.
    if Path('failures').exists():
        for p in Path('failures').rglob('*'):
            if p.is_file():
                saved=dest/p
                saved.parent.mkdir(parents=True,exist_ok=True)
                data=p.read_text().replace(str(ROOT),'diagnosis').replace(str(Path(sys.executable).parents[1]),'env')
                saved.write_text(data)
    shutil.copytree('readback',dest/'readback')
    with zipfile.ZipFile(dest/'timed.zip','x',zipfile.ZIP_DEFLATED) as z:
        for stage in STAGES:
            shutil.copy(stage+'.csv',dest/(stage+'.csv'))
            for p in sorted(Path(stage).iterdir()):
                z.write(p)
    with zipfile.ZipFile(dest/'events.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (Path('.'),Path('repeat')):
            d=dest/folder
            d.mkdir(exist_ok=True)
            for name in TABLES:
                shutil.copy(folder/name,d/name)
            for pattern in ('events_*','flags_*','profile.py','system.json'):
                for p in sorted(folder.glob(pattern)):
                    z.write(p)
    with zipfile.ZipFile(dest/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in [HERE,ROOT/'v14',ROOT/'v13',ROOT.parent/'src']:
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    z.write(p,p.relative_to(ROOT.parent))
        for p in sorted(Path('.').glob('driver_*.py')):
            z.write(p,'drivers/'+p.name)
        for p in [ROOT/'src/trace_origin.py',ROOT/'src/long_origin.py',ROOT.parent.parent/'database/v12/probe.py']:
            z.write(p,'shared/'+p.name)
    with (dest/'build.sha256').open('x') as f:
        for pattern in ('gen/FastMesh.cpp','gen/Deposit.cpp','gen/Flex.cpp','gen/Audit.cpp','*plugin/*.dylib','probe/*plugin/*.dylib','initial_*.npz','omm.tar.gz'):
            for p in sorted(Path('.').glob(pattern)):
                f.write(f'{sha256(p.read_bytes()).hexdigest()}  {p}\n')
    summarize(dest,dest)
    from chart16 import render
    render(dest)
    with (dest/'SHA256SUMS').open('x') as f:
        for p in sorted(dest.rglob('*')):
            if p.is_file() and p.name!='SHA256SUMS':
                f.write(f'{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(dest)}\n')

if __name__=='__main__':
    archive(Path(sys.argv[1]))
