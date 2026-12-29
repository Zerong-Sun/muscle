"""Extend the published V14 probes to twelve independent starting velocities."""
import importlib
import os
from pathlib import Path
import subprocess
import sys
from tasks import SEEDS, config, verify
import physics

def launch(op,arm):
    log=Path(op+'_'+arm+'.log')
    with log.open('x') as f:
        subprocess.run([sys.executable,__file__,op,arm],env=config(arm),stdout=f,stderr=f,check=True)
    if op in ('evaluate','paths'):
        verify(log,arm)
    print(op,arm,flush=True)

if __name__=='__main__':
    op,*args=sys.argv[1:]
    if op=='all':
        launch('snapshots','V14')
        launch('reference','V14')
        for arm in args:
            launch('evaluate',arm)
            launch('paths',arm)
    else:
        physics.SEEDS=SEEDS
        physics.driver=importlib.import_module(os.environ['DRIVER'])
        sys.modules['run']=physics.driver
        if op in ('snapshots','reference'):
            getattr(physics,op)()
        else:
            {'evaluate':physics.evaluate,'paths':physics.paths}[op](*args)
