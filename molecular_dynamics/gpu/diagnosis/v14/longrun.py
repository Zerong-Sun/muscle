"""Long-energy runs in independent processes. Never use these concurrent runs as timings."""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys

from runmesh import launch,signatures
from model import LONG_SEEDS, ARCH,BASE,OPTIONS


def gate(arms):
    for d in ['fastplugin','probe/fastplugin']:
        p=Path(d)/'libOpenMMOpenCL.dylib'
        assert b'V14_FAST' in p.read_bytes()
        print(signatures(ARCH/'v12',p,Path('gen')),p,flush=True)
    for arm in arms:
        launch(arm,'gate_'+arm,101,5,mode='long')
        with open(f'gate_{arm}_{arm}_101.csv') as f,(ARCH/'v13/long_V12_split_101.csv').open() as g:
            a=list(csv.DictReader(f))
            b=list(csv.DictReader(g))[:11]
            matches=sum(x['xv_sha256']==y['xv_sha256'] for x,y in zip(a,b))
            assert len(a)==11 and a[0]['xv_sha256']==b[0]['xv_sha256']
            if OPTIONS[arm]==BASE:
                assert matches==11
            print(arm,matches,flush=True)


def simulate(pair):
    arm,seed=pair
    tag=f'ns_{seed}_{arm}'
    launch(arm,tag,seed,1000,mode='long')
    print(Path(tag+'.log').read_text().strip(),flush=True)


def jobs(arms):
    return [(arm,seed) for seed in LONG_SEEDS for arm in arms if arm!='V13' or seed>505]


if __name__=='__main__':
    mode,*arms=sys.argv[1:]
    if mode=='gate':
        gate(arms)
    elif mode=='run':
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(simulate,[job for job in jobs(arms) if job[1]<=505]))
    else:
        raise ValueError(mode)
