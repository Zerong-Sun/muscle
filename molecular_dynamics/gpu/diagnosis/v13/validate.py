"""Rebuild/list audit and matched simulation entry points. Run in V13 scratch."""
import importlib
import os
from pathlib import Path
import subprocess
import sys
from trials import HERE, ARCH, config, run

SELECTED='V12_split'
SEEDS=(101,202,303,404,505)


def drift(arm,seed,ps):
    # Reuse V12's state hashing and constraint measurements verbatim.
    sys.modules['run'] = importlib.import_module(os.environ['DRIVER'])
    sys.path.insert(0,str(HERE.parent/'src'))
    import trace_origin
    trace_origin.run(arm,seed,ps,'long')


def launch(arm,seed,ps):
    subprocess.run([sys.executable,__file__,'drift',arm,str(seed),str(ps)],env=config(arm),check=True)


def lists(arms, seeds):
    d = Path('audit')
    d.mkdir(exist_ok=True)
    for arm in arms:
        for seed in seeds:
            name = d/f'{arm}_{seed}'
            run(arm,str(name),250,seed,'list')
            rows = [[int(x) for x in line.split(',')[1:]] for line in name.with_suffix('.log').read_text().splitlines()
                    if line.startswith('LIST,')]
            assert [r[0] for r in rows]==[0,4,9,30,101,250]
            print(arm,seed,rows[-1],flush=True)
            assert all(r[-3:]==[0,0,0] for r in rows)


if __name__=='__main__':
    if sys.argv[1]=='drift':
        drift(sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
    elif sys.argv[1]=='post':
        for arm in [SELECTED,'B-normal_split']:
            run(arm, 'audit/'+arm+'_303', 1000, 303, 'post')
    elif sys.argv[1]=='list':
        lists(sys.argv[2:], SEEDS[:2])
    elif sys.argv[1]=='long':
        for seed in SEEDS:
            launch(SELECTED,seed,1000)
    elif sys.argv[1]=='dual':
        for seed in SEEDS:
            launch('B-normal_split',seed,1000)
