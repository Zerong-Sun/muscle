"""Matched V11/V12 1 ns validation, only new controls need to run."""
from pathlib import Path
import sys
import subprocess
from long_origin import V11, SEEDS as OLD_SEEDS, HERE, BASE, env
from trace_origin import batch

NEW = (1212,1313,1414)
SEEDS = (*OLD_SEEDS,*NEW)


def controls():
    for seed in NEW:
        if not Path(f'initial_{seed}.npz').exists():
            subprocess.run([sys.executable,HERE/'long_fp.py','initial',str(seed)],env=env(BASE),check=True)
    batch('extra',['bond100'],NEW,1000)


if __name__=='__main__' and sys.argv[1:]==['controls']:
    controls()
