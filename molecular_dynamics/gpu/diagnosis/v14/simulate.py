"""Fixed Villin experiment, no checkpoints. Never overwrite an existing measurement."""
import argparse
from pathlib import Path
from hashlib import sha256
from runmesh import launch
from model import FINAL


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('version',choices=['V13','V14','V14F'])
    p.add_argument('--seed',type=int,default=101)
    p.add_argument('--ps',type=int,default=10)
    a=p.parse_args()
    if a.ps<=0 or not 0<a.seed<2**31:
        p.error('Use positive ps and a positive 31-bit seed.')
    arm=dict(zip(['V13','V14','V14F'],FINAL))[a.version]
    for line in Path('gate.log').read_text().splitlines():
        if line.endswith('.dylib'):
            h,n=line.split()
            if sha256(Path(n).read_bytes()).hexdigest()!=h:
                raise RuntimeError('Fast plugin changed. Rebuild the scratch tree.')
    if 'tickfive 11' not in Path('gate.log').read_text().splitlines():
        raise RuntimeError('Run longrun.py gate before measuring.')
    tag=f'{a.version}_{a.seed}_{a.ps}ps'
    if any(Path(tag+suffix).exists() for suffix in ['.log','.csv','.json']):
        raise FileExistsError(tag)
    elapsed=launch(arm,tag,a.seed,a.ps*500)
    print(f'{tag}.csv  wall {elapsed:.5f} s')


if __name__=='__main__':
    main()
