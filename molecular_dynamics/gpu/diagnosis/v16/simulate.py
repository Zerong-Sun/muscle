"""Run a continuous, fixed-box Villin trajectory using the V14 or V16 research build."""
import argparse
from pathlib import Path
from hashlib import sha256
from tasks import launch
from panels16 import CANDIDATE

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('version',choices=['V14','V16','sort-only'])
    p.add_argument('--seed',type=int,default=101)
    p.add_argument('--ps',type=int,default=10)
    a=p.parse_args()
    if a.ps<=0 or not 0<a.seed<2**31:
        p.error('Use positive ps and a positive 31-bit seed.')
    arm={'V14':'V14','V16':CANDIDATE,'sort-only':'largeSort'}[a.version]
    if 'tickfive 11' not in Path('gate.log').read_text().splitlines():
        raise RuntimeError('V14 gate missing. Run setup.sh in a clean directory.')
    source=Path('gen/FastMesh.cpp')
    if sha256(source.read_bytes()).hexdigest()!='6e29508b9de2dadc0b93b76ce76406d1ba7abd47743b3d9d264fd1cfde2fec77':
        raise RuntimeError('Unexpected baseline source.')
    tag=f'{a.version}_{a.seed}_{a.ps}ps'
    if any(Path(tag+suffix).exists() for suffix in ['.log','.csv','.json']):
        raise FileExistsError(tag)
    elapsed=launch(arm,tag,a.seed,a.ps*500)
    print(f'{tag}.csv  wall {elapsed:.5f} s')

if __name__=='__main__':
    main()
