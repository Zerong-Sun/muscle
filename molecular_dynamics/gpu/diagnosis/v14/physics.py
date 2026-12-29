"""V13 snapshots on holdout seeds, double precision references and reciprocal work."""
import importlib
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from model import ROOT, ARCH, SEEDS
from runmesh import config,verify


def snapshots():
    # Two frames from each independent V13 velocity start; no thermostat.
    rows=[]
    for seed in SEEDS:
        c,it,_=driver.context()
        with np.load(f'initial_{seed}.npz') as a:
            c.setPositions(a['x'])
            c.setVelocities(a['v'])
        for j in range(5):
            it.step(250)
            st=c.getState(energy=True,positions=True,velocities=True)
            if j in (0,4):
                rows.append(st.getPositions(asNumpy=True)._value)
        del c,it
    with open('held.npz','xb') as f:
        np.savez_compressed(f,x=np.array(rows),seeds=SEEDS,steps=[250,1250])


def reference():
    from truth import probe
    x=np.load('held.npz')['x']
    c,it,_=driver.context(reference=True)
    mm=driver.mm
    system=c.getSystem()
    F0,E0=probe.evaluate(system,x)
    nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
    sub=mm.System()
    sub.setDefaultPeriodicBoxVectors(*system.getDefaultPeriodicBoxVectors())
    q=mm.XmlSerializer.clone(nb)
    for i in range(system.getNumParticles()):
        sub.addParticle(system.getParticleMass(i))
        q.setParticleParameters(i,*nb.getParticleParameters(i)[:2],0.)
    for i in range(q.getNumExceptions()):
        q.setExceptionParameters(i,*nb.getExceptionParameters(i)[:4],0.)
    q.setUseDispersionCorrection(False)
    sub.addForce(q)
    fb,eb=probe.evaluate(sub,x)
    q.setCutoffDistance(1.4)
    q.setPMEParameters(3.7,108,100,90)
    ft,et=probe.evaluate(sub,x)
    # Isolate the reciprocal error at the unmodified alpha.
    q.setCutoffDistance(1.)
    q.setPMEParameters(3.12341327434,108,100,90)
    q.setReciprocalSpaceForceGroup(2)
    ref=mm.Context(sub,mm.VerletIntegrator(.002),mm.Platform.getPlatformByName('Reference'))
    R,U=[],[]
    for pos in x:
        ref.setPositions(pos)
        state=ref.getState(energy=True,forces=True,groups=4)
        R.append(state.getForces(asNumpy=True)._value)
        U.append(state.getPotentialEnergy()._value)
    with open('truth.npz','xb') as f:
        np.savez_compressed(f,F=F0+(ft-fb),E=E0+(et-eb),R=R,U=U)


def evaluate(arm):
    c,it,_=driver.context(split=True)
    values=[]
    for pos in np.load('held.npz')['x']:
        c.setPositions(pos)
        st=c.getState(forces=True,energy=True)
        q=c.getState(forces=True,energy=True,groups=4)
        values.append((st.getForces(asNumpy=True)._value,st.getPotentialEnergy()._value,
                       q.getForces(asNumpy=True)._value,q.getPotentialEnergy()._value))
    with open('eval_'+arm+'.npz','xb') as f:
        np.savez_compressed(f,**dict(zip(('F','E','R','U'),map(np.array,zip(*values)))))


def paths(arm):
    # Probe dU/dt = -F.dx/dt for the entire reciprocal group. Each water
    # is translated rigidly along a seeded direction, preserving constraints.
    c,it,_=driver.context(split=True)
    data=[]
    for seed,base in zip(SEEDS,np.load('held.npz')['x'][1::2]):
        rng=np.random.default_rng(seed+140000)
        direction=np.zeros_like(base)
        direction[584:]=np.repeat(rng.choice([-1.,1.],size=(2761,3)),3,axis=0)
        for j in range(-32,33):
            t=j*2.**-10
            c.setPositions(base+t*direction)
            s=c.getState(forces=True,energy=True,groups=4)
            F=s.getForces(asNumpy=True)._value
            data.append([seed,t,s.getPotentialEnergy()._value,-np.sum(F*direction)])
    np.savetxt('paths_'+arm+'.csv',np.array(data),delimiter=',',header='seed,t_nm,U_kJ_mol,minus_F_dot_dxdt',comments='')


def launch(op,arm):
    log=Path(op+'_'+arm+'.log')
    with log.open('x') as f:
        subprocess.run([sys.executable,__file__,op,arm],env=config(arm),stdout=f,stderr=f,check=True)
    verify(log,arm)


if __name__=='__main__':
    op,*args=sys.argv[1:]
    if op=='all':
        launch('snapshots','V13')
        launch('reference','V13')
        for arm in args:
            launch('evaluate',arm)
            launch('paths',arm)
    else:
        driver=importlib.import_module(os.environ['DRIVER'])
        sys.modules['run']=driver
        if op=='snapshots':
            snapshots()
        elif op=='reference':
            reference()
        else:
            {'evaluate':evaluate,'paths':paths}[op](*args)
