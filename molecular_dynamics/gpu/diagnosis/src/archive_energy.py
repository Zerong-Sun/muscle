"""Archive V10 measurements in a new directory, without modifying prior runs."""
import gzip
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile

import confirm_energy as fast
from schedule_report import OPTIONS, schedule, repeat
from energy_plot import plot
from ablate_energy import FACTORS
from archive_rounds import pack_frames
from energy_report import ALL, AUDIT, BATCHES, NAMES, SEEDS, V9, V10, summarize


def measurements(dst,trial,files,variants,batches):
    for v in variants:
        for kind in ('events','flags'):
            p = trial/(kind+'_'+v+'.json')
            files.append(p)
            log = p.with_suffix('.log')
            (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))
    for stage in batches:
        files.append(trial/(stage+'.csv'))
        with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
            for p in sorted((trial/stage).glob('r*')):
                z.write(p,p.name)
    for p in files:
        shutil.copyfile(p,dst/p.name)
    with (dst/'build.sha256').open('x') as out:
        for p in sorted((trial/'gen').glob('*.cpp')):
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.relative_to(trial),sep='  ',file=out)


def optimized(dst):
    dst.mkdir()
    folder = Path('fast')
    files = [folder/n for n in ('fast_host.txt','system.json','probe.log','confirm0.log','confirm1.log',
                                'clocks.csv','arrays.csv','module.csv','kernel.csv','memory.csv',
                                'fast_vs_V2.csv','fast_vs_V9.csv')]
    files.extend(folder/n for n in ('tiles.csv','audit.csv'))
    for pattern in ('pair_*.csv','broad_*.csv'):
        files.extend(folder.glob(pattern))
    pack_frames(dst,[V9,fast.FAST],folder)
    files.extend(folder/f'stability_{seed}_{fast.FAST}.csv' for seed in ALL)
    files.extend(folder/f'pilot_{v}.csv' for v in OPTIONS)
    measurements(dst,folder,files,OPTIONS,fast.BATCHES)
    schedule(dst,dst)
    repeat(dst,dst)


def archive(dst):
    dst.mkdir()
    trial = Path('trial')
    files = [Path(n) for n in ('host.txt','system.json','controls.log')]
    for seed in ALL[len(SEEDS):]:
        files.extend([Path(f'initial_{seed}.npz'),Path(f'stability_{seed}_{V9}.csv')])
    files.extend(trial/f'stability_{seed}_{V10}.csv' for seed in ALL)
    files.extend(trial/f'stability_{s}_{V9}-{arm}.csv' for s in SEEDS[:3] for arm in FACTORS)
    files.extend(trial/n for n in ('ablate.log','long.log','screen.log','half10.log','replay.log','isolated.log','timing_host.txt',
                                  'tiles.csv','audit.csv','clocks.csv','arrays.csv','module.csv','kernel.csv',
                                  'memory.csv','interleave_V2.csv','interleave_V9.csv'))
    for pattern in ['screen_*.csv','replay_*.csv','isolated_*.csv','free_*.csv','pair_*.csv','broad_*.csv']:
        files.extend(trial.glob(pattern))
    # An aborted replay used a stricter bitwise round-trip assertion. Keep the
    # partial data and first exception without machine-specific absolute paths.
    partial = trial/'partial_control.csv'
    if partial.exists():
        files.append(partial)
        log = (trial/'partial.log').read_text().split('AssertionError',1)[0]
        (dst/'partial.log').write_text(log.replace(str(Path(__file__).resolve().parent)+'/', '')+'AssertionError\n')
    measurements(dst,trial,files,NAMES,BATCHES)
    pack_frames(dst,AUDIT,trial)
    summarize(dst,dst)
    (dst/'drift.svg').write_text(plot(dst))
    gpu = Path(__file__).resolve().parents[2]
    with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(Path('early').glob('*.py')):
            z.write(p,p.as_posix())
        for folder in (gpu/'src',gpu/'diagnosis/src'):
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    z.write(p,p.relative_to(gpu))
        z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
        for name in ['dual','fp7']:
            p = trial/'gen'/(name+'.cl')
            assert p.read_bytes()==(Path('gen')/p.name).read_bytes()
            z.write(p,'gen/'+p.name)
    optimized(dst/'fast')
    with (dst/'SHA256SUMS').open('x') as out:
        for p in sorted(dst.rglob('*')):
            if p.is_file() and p.name!='SHA256SUMS':
                print(hashlib.sha256(p.read_bytes()).hexdigest(),p.relative_to(dst),sep='  ',file=out)


if __name__=='__main__':
    archive(Path(sys.argv[1]))
