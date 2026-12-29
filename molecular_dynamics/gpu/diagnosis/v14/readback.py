"""Use identical saved coordinates to distinguish total-energy and reciprocal variability."""
import csv
import importlib
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from runmesh import config,verify


def measure(arm,path):
    driver=importlib.import_module(os.environ['DRIVER'])
    c,it,_=driver.context(split=True)
    rows=[]
    with np.load('eval_'+arm+'.npz') as archive:
        for i,x in enumerate(np.load('held.npz')['x']):
            c.setPositions(x)
            s=c.getState(energy=True,forces=True)
            F=s.getForces(asNumpy=True)._value
            assert np.array_equal(F,archive['F'][i])
            energies=[s.getPotentialEnergy()._value]
            for group in [4,2,1]:
                energies.append(c.getState(energy=True,forces=True,groups=group).getPotentialEnergy()._value)
            rows.append([i,*energies])
    with path.open('x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['frame','total','reciprocal','direct','rest'])
        w.writerows(rows)


def panel():
    root=Path('readback')
    root.mkdir()
    for i in range(8):
        for arm in (['V13','tickfive'] if i%2==0 else ['tickfive','V13']):
            path=root/f'{arm}_{i}.csv'
            with path.with_suffix('.log').open('x') as f:
                subprocess.run([sys.executable,__file__,arm,str(path)],env=config(arm),check=True,stdout=f,stderr=f)
            verify(path.with_suffix('.log'),arm)


if __name__=='__main__':
    if len(sys.argv)==1:
        panel()
    else:
        measure(sys.argv[1],Path(sys.argv[2]))
