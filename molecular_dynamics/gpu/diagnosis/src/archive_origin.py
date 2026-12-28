"""Pack the V11 screens, failed setup, device measurements and matched trajectories."""
import gzip
import hashlib
from pathlib import Path
import sys
import zipfile

from archive_energy import measurements
from archive_rounds import pack_frames
from bench_origin import NAMES, BATCHES, LABEL, FAST, V11
from origin_report import SEEDS, NEW, PILOT, MODES, path, summarize
from origin_plot import plot


def archive(dst):
    dst.mkdir()
    trial,refine = Path('trial'),Path('refine')
    files = [Path(n) for n in ('controls.log','host.txt','system.json','mass.csv')]
    for seed in NEW:
        files.extend([Path(f'initial_{seed}.npz'),Path(f'stability_{seed}_{FAST}.csv')])
    files.extend(trial/n for n in ('screen.log','walk.log','free_control.csv','free_carry.csv'))
    for mode in MODES:
        folder = trial if (trial/f'walk_{mode}.csv').exists() else refine
        files.append(folder/f'walk_{mode}.csv')
        if mode!='control':
            files.extend(folder/f'screen_{mode}_{s}.csv' for s in PILOT)
    files.extend(refine/n for n in ('refine.log','long0.log','long1.log','factor.log','timing_host.txt',
                                    'tiles.csv','audit.csv','clocks.csv','arrays.csv','kernel.csv',
                                    'module.csv','memory.csv','disabled.json'))
    for v in NAMES[:3]:
        files.append(refine/f'alternate_{LABEL[v]}.csv')
    files.extend(path(refine,s,'bond100') for s in SEEDS)
    for s in PILOT:
        files.extend(path(refine,s,v) for v in ('bond','cm100'))
    for v in [FAST,V11]:
        files.extend(refine/f'{name}_{v}.csv' for name in ('pair','broad'))
    race = Path('setup_race.log')
    if race.exists():
        msg = [x for x in race.read_text().splitlines() if 'FileNotFoundError:' in x or
               x.startswith('Starting ') or "np.loadtxt('constraints.csv'" in x]
        (dst/'start_failure.log').write_text('\n'.join(msg)+'\n')
    (dst/'disabled.log.gz').write_bytes(gzip.compress((refine/'disabled.log').read_bytes(),mtime=0))
    measurements(dst,refine,files,NAMES,BATCHES)
    for name,folder in [('control',Path('.')),('trial',trial)]:
        with (dst/(name+'_build.sha256')).open('x') as out:
            for p in sorted((folder/'gen').glob('*.cpp')):
                print(hashlib.sha256(p.read_bytes()).hexdigest(),p.relative_to(folder),sep='  ',file=out)
    pack_frames(dst,NAMES,refine)
    summarize(dst,dst)
    (dst/'drift.svg').write_text(plot(dst))
    gpu = Path(__file__).resolve().parents[2]
    with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (gpu/'src',gpu/'diagnosis/src'):
            for f in sorted(folder.iterdir()):
                if f.is_file():
                    z.write(f,f.relative_to(gpu))
        z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
        for f in sorted(Path('initial_src').glob('*.py')):
            z.write(f,f.as_posix())
        for name in ('fp7.cl','dual.cl'):
            p = refine/'gen'/name
            assert all(p.read_bytes()==(q/'gen'/name).read_bytes() for q in (Path('.'),trial))
            z.write(p,'gen/'+name)
    with (dst/'SHA256SUMS').open('x') as out:
        for p in sorted(dst.iterdir()):
            if p.name!='SHA256SUMS':
                print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=out)


if __name__=='__main__':
    archive(Path(sys.argv[1]))
