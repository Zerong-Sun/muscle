"""Replay the first 2 ps with extra state queries. Exclude replay from throughput tests."""
from pathlib import Path
import os,sys,subprocess,csv,hashlib
import numpy as np
here=Path(__file__).resolve().parent
md=here.parents[1]/'ordered/src/md.py'
checkpoints=sorted(set([0,1,2,5,10,20,50,100,150,200]+list(range(250,1001,250))))
if len(sys.argv)==1:
    for v in ['combo','joint','compact','tight']:
        subprocess.run([sys.executable,__file__,v],check=True,env=dict(os.environ,OPENMM_CPU_THREADS='4',OPENMM_PLUGIN_DIR=str(Path(v).resolve())))
    sys.exit()
v=sys.argv[1]
sys.argv=[str(md),'separation_'+v,'101','1000','250','4']
# Reuse the exact setup, constraints, seed and velocity convention of the production run.
setup=md.read_text().split("path=Path('archive')/tag")[0]
exec(compile(setup,str(md),'exec'))
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def rms(x):return np.sqrt(np.mean(np.sum(x*x,axis=1)))
box=np.diag(g.getPeriodicBoxVectors().value_in_unit(u.nanometer))
ca=[a.index for a in top.topology.atoms() if a.name=='CA']
assert len(ca)==35
last=0
with open(f'archive/separation_{v}.csv','w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('step ps rms_nm max_nm ca_rms_nm v_rms_nm_ps f_rel_l2 delta_E_kJ_mol x_sha256 v_sha256 f_sha256 ek_sha256'.split())
    for k in checkpoints:
        if k>last:integ.step(k-last)
        last=k
        state=ctx.getState(positions=True,velocities=True,forces=True,energy=True)
        x,y,f=[fn(asNumpy=True)._value for fn in [state.getPositions,state.getVelocities,state.getForces]]
        e=np.array([state.getPotentialEnergy()._value,state.getKineticEnergy()._value])
        path=f'replay_{k}.npz'
        if v=='combo':np.savez(path,x=x,y=y,f=f,e=e)
        with np.load(path) as b:
            dx=x-b['x'];dx-=box*np.rint(dx/box)
            metrics=rms(dx),np.max(np.linalg.norm(dx,axis=1)),rms(dx[ca]),rms(y-b['y']),np.linalg.norm(f-b['f'])/np.linalg.norm(b['f']),sum(e)-sum(b['e'])
            if v=='combo':assert all(a==0 for a in metrics)
            w.writerow([k,.002*k,*metrics,*map(digest,(x,y,f,e))])
        out.flush()
