"""Same-coordinate, independent Reference calculations, including a tighter Coulomb split."""
import importlib
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

from trials import ARCH, HERE, config
from patch import ALPHAS, BASE, SRC

ROOT=SRC.parents[1]
sys.path.insert(0,str(ROOT/'database/v12'))
import probe


def positions():
    # Nine previous calibration frames and ten other 50--950 ps stock frames.
    with np.load(ARCH/'v12/readings.npz') as a:
        cal=a['coord']
    with np.load(ROOT/'gpu/results/v1/ns_stock_202.frames.npz') as a:
        other=a['x'][1::2]
    assert cal.shape==(9,8867,3) and other.shape==(10,8867,3)
    return np.concatenate([cal,other])


def reference(x):
    from run import context, mm
    ctx,integrator,_ = context(reference=True)
    s=ctx.getSystem()
    f0,e0=probe.evaluate(s,x)
    with np.load(ARCH/'v12/readings.npz') as a:
        np.testing.assert_allclose(f0[:9],a[str(a['reference_full'])],atol=1e-7,rtol=0)
        np.testing.assert_allclose(e0[:9],a['reference_energy_full'],atol=1e-6,rtol=0)
    nb=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
    cs=mm.System()
    cs.setDefaultPeriodicBoxVectors(*s.getDefaultPeriodicBoxVectors())
    q=mm.XmlSerializer.clone(nb)
    for i in range(s.getNumParticles()):
        cs.addParticle(s.getParticleMass(i))
        q.setParticleParameters(i,*nb.getParticleParameters(i)[:2],0.)
    for i in range(nb.getNumExceptions()):
        q.setExceptionParameters(i,*nb.getExceptionParameters(i)[:4],0.)
    q.setUseDispersionCorrection(False)
    cs.addForce(q)
    ref={}
    for name,cut,a,grid in [('base',1.,BASE,(42,40,36)),('A',.9,ALPHAS[0],(54,50,45)),
                            ('B',.9,ALPHAS[1],(54,50,45)),('tight',1.4,3.7,(108,100,90))]:
        q.setCutoffDistance(cut)
        q.setPMEParameters(a,*grid)
        f,e=probe.evaluate(cs,x)
        if name=='base':
            fb,eb=f,e
        ref[name+'_F']=f0+(f-fb)
        ref[name+'_E']=e0+(e-eb)
    with open('reference.npz','xb') as out:
        np.savez_compressed(out,**ref)


def evaluate(arm,x):
    c,it,_=importlib.import_module(os.environ['DRIVER']).context()
    f,e=[],[]
    for pos in x:
        c.setPositions(pos)
        st=c.getState(forces=True,energy=True)
        f.append(st.getForces(asNumpy=True)._value)
        e.append(st.getPotentialEnergy()._value)
    with open('frame_'+arm+'.npz','xb') as out:
        np.savez_compressed(out,F=f,E=e)


if __name__=='__main__':
    if sys.argv[1]=='reference':
        reference(positions())
    elif sys.argv[1]=='gpu':
        evaluate(sys.argv[2],positions())
    else:
        for arm in sys.argv[1:]:
            subprocess.run([sys.executable,__file__,'gpu',arm],env=config(arm),check=True)
