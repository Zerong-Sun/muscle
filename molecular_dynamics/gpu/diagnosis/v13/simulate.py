"""Run one fixed Villin benchmark in a verified scratch build. Outputs energies, not restart files."""
import argparse
from pathlib import Path
from preflight import replay, signatures
from trials import ARCH, run

VARIANTS = {'V12':'V12', 'V13':'V12_split', 'V13Q':'B-normal_split',
            'Hilbert':'V12_hilbert', 'stock':'stock'}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('variant',choices=VARIANTS)
    p.add_argument('--ps',type=int,default=10)
    p.add_argument('--seed',type=int,default=101)
    args=p.parse_args()
    if args.ps<=0 or not 0<args.seed<2**31:
        p.error('require a positive integer duration in ps and a positive 31-bit seed')
    version=ARCH/'v12'
    digest=signatures(version,Path('plugin/libOpenMMOpenCL.dylib'),Path('gen'))
    replay(Path('long_V12_101.csv'),version/'confirm_close_101.csv')
    if digest not in Path('preflight.log').read_text().split():
        raise RuntimeError('Plugin changed. Repeat validation in a fresh directory.')
    tag=f'{args.variant}_{args.seed}_{args.ps}ps'
    wall,loop,init=run(VARIANTS[args.variant],tag,args.ps*500,args.seed)
    print(f'{tag}.csv  process {wall:.4f} s  loop {loop:.4f} s  setup {init:.4f} s')


if __name__=='__main__':
    main()
