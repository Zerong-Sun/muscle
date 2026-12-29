"""Keep V13 inputs, diagnostic logs and measurements separate from previous versions."""
from hashlib import sha256
from pathlib import Path
import shutil
import sys
import zipfile

from report import SETUPS, ROOT, PROFILE, summarize

HERE=Path(__file__).resolve().parent


def pack(dest):
    # Run in the scratch directory. Refuse to replace a completed archive.
    dest.mkdir(parents=True,exist_ok=True)
    if any(dest.iterdir()):
        raise FileExistsError(dest)
    # Optional rejected pilot from a different build, never included in the analysis.
    if Path('invalid-run.zip').is_file():
        shutil.copy('invalid-run.zip',dest/'invalid-run.zip')
    for name in ['preflight.log','host.txt','system.json','constraints.csv','long.log','dual.log','confirm.log',
                 'reference.npz','arrays.csv','clocks.csv','module.csv','kernel.csv','memory.csv',
                 *(s+'.csv' for s in SETUPS)]:
        shutil.copy(name,dest/name)
    for pattern in ('scan_*.csv','long_*.csv','frame_*.npz'):
        for path in sorted(Path('.').glob(pattern)):
            shutil.copy(path,dest/path)
    shutil.copytree('audit',dest/'audit')
    with zipfile.ZipFile(dest/'timed.zip','x',zipfile.ZIP_DEFLATED) as raw:
        for s in SETUPS:
            for path in sorted(Path(s).iterdir()):
                raw.write(path)
    with zipfile.ZipFile(dest/'traces.zip','x',zipfile.ZIP_DEFLATED) as raw:
        for arm in PROFILE:
            for mode in ('events','flags'):
                for suffix in ('csv','log','json'):
                    raw.write(f'{mode}_{arm}.{suffix}')
        raw.write('profile.py')
    with zipfile.ZipFile(dest/'source.zip','x',zipfile.ZIP_DEFLATED) as raw:
        for folder in [HERE,ROOT.parent/'src']:
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    raw.write(p,p.relative_to(ROOT.parent))
        for p in sorted(Path('.').glob('driver_*.py')):
            raw.write(p,'generated/'+p.name)
        for d,names in [(ROOT/'src',['trace_origin.py','split_pair.py']),
                        (ROOT.parent.parent/'database/v12',['probe.py'])]:
            for name in names:
                raw.write(d/name,'shared/'+name)
    with (dest/'build.sha256').open('x') as f:
        for pattern in ('gen/*.cpp','gen/*.h','plugin/*.dylib','list/*.dylib','probe/plugin/*.dylib',
                        'pair/*.dylib','post/*.dylib','initial_[12345]0?.npz'):
            for path in sorted(Path('.').glob(pattern)):
                f.write(f'{sha256(path.read_bytes()).hexdigest()}  {path}\n')
    from batch_report import pack_batch, summarize_batch
    pack_batch(dest)
    summarize_batch(dest,dest)
    summarize(dest,dest)
    from plot import render
    render(dest,dest)
    with (dest/'SHA256SUMS').open('x') as f:
        for p in sorted(dest.rglob('*')):
            if p.is_file() and p.name!='SHA256SUMS':
                f.write(f'{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(dest)}\n')


if __name__=='__main__':
    pack(Path(sys.argv[1]))
