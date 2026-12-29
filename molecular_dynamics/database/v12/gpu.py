"""Compare stock, stock with just a larger PME grid, and V12 in fresh processes."""
import csv
import hashlib
import itertools
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import time
import zipfile

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT/'gpu/src'
sys.path.insert(0, str(SRC))
import bench

V12 = 'wg128-narrow-dual-wide-center-motion-rank-fp7-close'
ARMS = ('stock', 'grid', 'V12')


def run():
    if Path('gpu.csv').exists():
        raise FileExistsError('Use a fresh working directory')
    plugin = Path('plugin/libOpenMMOpenCL.dylib')
    blob = plugin.read_bytes()
    if not all(flag in blob for flag in (b'MD_SYNC\0', b'MD_POLISH_TIGHT\0', b'MD_CARRY\0')):
        raise RuntimeError('Rebuild from the pinned V12 sources before timing')

    for name in (ROOT/'data/v1').iterdir():
        if name.suffix in ('.gro','.itp','.top'):
            shutil.copy(name, name.name)
    src = (SRC/'run.py').read_text()
    assert src.count(',42,40,36)') == 1
    Path('fine.py').write_text(src.replace(',42,40,36)', ',54,50,45)'))
    Path('normal.py').write_text(src)
    paths = [Path('plugin/libOpenMMOpenCL.dylib'), Path('normal.py'), Path('fine.py'), SRC/'bench.py']
    Path('build.txt').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n' for p in paths))
    rng = random.Random(2912)
    plans = list(itertools.permutations(ARMS))*2
    rng.shuffle(plans)
    with open('gpu.csv','x') as f, zipfile.ZipFile('raw.zip','x',zipfile.ZIP_DEFLATED) as archive:
        for filename in ('normal.py','fine.py','build.txt'):
            archive.write(filename)
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['round','order','seed','arm','steps','wall_s','loop_s','init_s'])
        for i, order in enumerate([ARMS,*plans], -1):
            seed = 29123+101*i
            steps = 250 if i<0 else 5000
            for j, arm in enumerate(order):
                tag = f'run{i}_{arm}'
                env = bench.env(V12 if arm=='V12' else 'stock')
                cmd = [sys.executable, 'fine.py' if arm=='grid' else 'normal.py', tag,
                       str(seed), str(steps), '250']
                start = time.perf_counter()
                subprocess.run(cmd, env=env, stdout=subprocess.DEVNULL, check=True)
                wall = time.perf_counter()-start
                meta = json.loads(Path(tag+'.json').read_text())
                assert meta['props']['DeviceName']=='Apple M2 Pro'
                for suffix in ('.json','.csv'):
                    archive.write(tag+suffix)
                w.writerow([i,j,seed,arm,steps,wall,meta['loop_s'],meta['init_s']])
                f.flush()


if __name__=='__main__':
    run()
