"""Evaluate identical positions without stepping. Direct group contains exceptions."""
from pathlib import Path
import csv,sys,subprocess
import numpy as np
from bench import env
if sys.argv[1]=='--one':
    from run import context
    name=sys.argv[2]
    c,i,_=context(split=True,reference=name=='reference')
    force=[]; energy=[]
    for k in range(0,500001,25000):
        x=np.load('ns_stock_101_%d.npy'%k)
        c.setPositions(x)
        st=c.getState(forces=True,energy=True,groups={1})
        force.append(st.getForces(asNumpy=True)._value)
        energy.append(st.getPotentialEnergy()._value)
    np.savez(name+'.npz',force=force,energy=energy)
    sys.exit()
names=['reference','stock','repeat',*sys.argv[1:]]
for v in names:
    subprocess.run([sys.executable,__file__,'--one',v],env=env('stock' if v in ['reference','repeat'] else v),check=True)
def compare(a,b):
    f=a['force']-b['force']
    norm=lambda v:np.sqrt(np.sum(v*v,axis=(1,2)))
    return [norm(f)/norm(b['force']),np.abs(f).max(axis=(1,2)),a['energy']-b['energy']]
with open('audit.csv','w') as f:
    w=csv.writer(f)
    w.writerow('variant ps ref_l2 ref_max ref_dE stock_l2 stock_max stock_dE'.split())
    for v in names[1:]:
        data=np.load(v+'.npz')
        delta=compare(data,np.load('reference.npz'))+compare(data,np.load('stock.npz'))
        assert np.all(np.isfinite(delta))
        for row in zip(range(0,1001,50),*delta):w.writerow([v,*row])
        print(v,np.max(np.abs(delta),axis=1),flush=True)
