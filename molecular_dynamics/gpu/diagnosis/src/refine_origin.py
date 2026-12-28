"""Second screen with low parts of coordinates in the constraint solve."""
import subprocess
import sys

from trace_origin import PILOT, batch, HERE, env, variant

EXTRA = ('bond100','all100','bond','both100')


if __name__=='__main__':
    for arm in EXTRA:
        print(arm,flush=True)
        subprocess.run([sys.executable,HERE/'walk_origin.py',arm],env=env(variant(arm)),check=True)
    batch('screen',EXTRA,PILOT,200)
