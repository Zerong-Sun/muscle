"""Read a single capped protein with the source PSF connectivity. No trajectories."""
from pathlib import Path
import os,sys
import numpy as np
import openmm as mm
from openmm import app,unit
HERE=Path(__file__).resolve().parent
MD=HERE.parents[2]

def load_domain(data,name):
    lines=[l for l in (data/(name+'.pdb')).read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
    x=np.array([[float(l[j:j+8]) for j in (30,38,46)] for l in lines])/10
    top=app.Topology()
    c=top.addChain()
    atoms=[]
    prev=None
    assert lines[0][12:16].strip()=='CAY' and lines[-6][12:16].strip()=='NT'
    for i,l in enumerate(lines):
        key=l[22:26]
        residue=l[17:21].strip()
        if i<6:
            key,residue='ace','ACE'
        if i>=len(lines)-6:
            key,residue='nme','NME'
        if key!=prev:
            r=top.addResidue(residue,c)
        a=top.addAtom(l[12:16].strip(),app.element.get_by_symbol(l[76:78].strip()),r)
        prev=key
        atoms.append(a)
    for i,j in np.loadtxt(data/(name+'.bonds'),dtype=int):
        top.addBond(atoms[i],atoms[j])
    return top,x

def create(data,name,seed,warm=None):
    assert mm.__version__=='8.6.1' and 'OPENMM_PLUGIN_DIR' not in os.environ
    if name=='villin':
        sys.path.insert(0,str(MD/'gpu/src'))
        from run import context
        os.chdir(MD/'data/v1')
        ctx,it,props=context()
        g=app.GromacsGroFile('warm.gro')
        top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),
                             includeDir=os.environ['GMX_INC']).topology
    else:
        top,x=load_domain(data,name)
        ff=app.ForceField('amber14/protein.ff14SB.xml','implicit/obc2.xml')
        s=ff.createSystem(top,nonbondedMethod=app.NoCutoff,constraints=app.HBonds,removeCMMotion=True)
        it=mm.LangevinMiddleIntegrator(320.,1.,.002)
        it.setRandomNumberSeed(seed)
        it.setConstraintTolerance(1.e-6)
        platform=mm.Platform.getPlatformByName('OpenCL')
        ctx=mm.Context(s,it,platform,{'Precision':'single','DeviceIndex':'0'})
        props={k:platform.getPropertyValue(ctx,k) for k in platform.getPropertyNames()}
        if warm is not None:
            ctx.setPositions(warm)
        else:
            ctx.setPositions(x)
            ctx.applyConstraints(1e-6)
            mm.LocalEnergyMinimizer.minimize(ctx,50.,30)
            ctx.applyConstraints(1e-6)
    assert props['DeviceName']=='Apple M2 Pro' and props['Precision']=='single'
    return top,ctx,it,props

if __name__=='__main__':
    import time
    t=time.perf_counter()
    top,ctx,it,p=create(Path('data'),sys.argv[1],21110)
    from torsions import graph
    a=graph(top)
    print(p,top.getNumAtoms(),len(a[1]),len(a[3]),ctx.getState(energy=True).getPotentialEnergy(),time.perf_counter()-t,flush=True)
    ctx.setVelocitiesToTemperature(320.,11007)
    for n in (100,500):
        t=time.perf_counter()
        it.step(n)
        print(n,ctx.getState(energy=True).getPotentialEnergy(),time.perf_counter()-t,flush=True)
