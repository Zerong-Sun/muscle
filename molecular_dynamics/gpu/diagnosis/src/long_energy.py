"""One ns per trajectory. New V9 controls use the unchanged V9 build."""
import subprocess
import sys
from pathlib import Path

from long_fp import BASE, HERE, SEEDS, V9, env

V10 = V9+'-both'
ALL = (*SEEDS, 606, 707, 808)


def launch(variant, seeds):
    for seed in seeds:
        if not Path(f'initial_{seed}.npz').exists():
            if variant != V9:
                raise FileNotFoundError(seed)
            subprocess.run([sys.executable, HERE/'long_fp.py', 'initial', str(seed)],
                           env=env(BASE), check=True)
        if Path(f'stability_{seed}_{variant}.csv').exists():
            raise FileExistsError(variant)
        print('Starting', seed, variant, flush=True)
        subprocess.run([sys.executable, HERE/'stability.py', str(seed), variant, '500000'],
                       env=env(variant), check=True)
        print('Completed', seed, variant, flush=True)


if __name__ == '__main__':
    if sys.argv[1:] == ['controls']:
        launch(V9, ALL[5:])
    elif sys.argv[1:] == ['test']:
        launch(V10, ALL)
    else:
        raise SystemExit('Expected controls or test')
