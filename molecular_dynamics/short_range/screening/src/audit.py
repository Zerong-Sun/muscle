"""Compare identical consecutive frames and unordered pair identities. Keep bulky bitsets in scratch."""
from pathlib import Path
import csv,os,sys,subprocess,ctypes as ct
import numpy as np
modes={'indexed':('indexed',0,.25),'strict':('prune',0,.25),'dual':('prune',.07,.25),
       'thin':('prune',0,.16),'shells':('shells',0,.25),'allbins':('shells',0,.25)}
if len(sys.argv)==1 or sys.argv[1]=='repeat':
    for name,(plugin,inner,outer) in modes.items():
        if len(sys.argv)>1 and name in ('indexed','thin'):continue
        env=dict(os.environ,OPENMM_PLUGIN_DIR=str(Path('audit_'+plugin).resolve()),OPENMM_CPU_THREADS='1',
                 NB_INNER=str(inner),NB_OUTER=str(outer))
        env.pop('NB_ALL_BINS',None)
        if name=='allbins':env['NB_ALL_BINS']='1'
        subprocess.run([sys.executable,__file__,name],env=env,check=True)
    with open('archive/isolate.csv','w') as file:
        out=csv.writer(file,lineterminator='\n')
        out.writerow(['reference','variant','frames','max_relative','max_force_component','max_energy_abs'])
        for x,y in [('strict','dual'),('strict','shells'),('shells','allbins')]:
            a,b=(np.load(v+'_audit.npz') for v in (x,y))
            diff=(a['forces']-b['forces']).reshape(100,-1)
            out.writerow([x,y,len(diff),np.max(np.linalg.norm(diff,axis=1)/np.linalg.norm(a['forces'].reshape(100,-1),axis=1)),np.abs(diff).max(),np.abs(a['energies']-b['energies']).max()])
    sys.exit()
import openmm as mm
from openmm import app,unit as u
name=sys.argv[1]
plugin=Path(os.environ['OPENMM_PLUGIN_DIR'])/'libOpenMMCPU.dylib'
assert str(plugin) in mm.pluginLoadedLibNames
lib=ct.CDLL(str(plugin))
lib.resetPairs.restype=ct.POINTER(ct.c_uint64)
lib.counts.restype=ct.POINTER(ct.c_int)
stats=np.ctypeslib.as_array(lib.counts(),shape=(4,))
truth=ct.CDLL(str(Path('truth.dylib').resolve())).truth
truth.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p]
truth.restype=None
g=app.GromacsGroFile('warm.gro')
top=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.getenv('GMX_INC','/opt/homebrew/share/gromacs/top'))
s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True)
nb=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
nb.setPMEParameters(3.12341327434,42,40,36)
nb.setForceGroup(3);nb.setReciprocalSpaceForceGroup(4)
integ=mm.VerletIntegrator(0.002)
integ.setConstraintTolerance(1e-6)
ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'1'})
ctx.setPositions(g.positions)
ctx.setVelocities(np.array([[float(r[k:k+8]) for k in (44,52,60)] for r in Path('warm.gro').read_text().splitlines()[2:-1]]))
ctx.applyConstraints(1e-6);ctx.applyVelocityConstraints(1e-6)
box=np.ascontiguousarray(np.diag(g.getPeriodicBoxVectors().value_in_unit(u.nanometer)),dtype=np.float64)
exc=np.array([nb.getExceptionParameters(i)[:2] for i in range(nb.getNumExceptions())],dtype=np.int32)
n=s.getNumParticles()
assert n==8867 and len(exc)==11469
words=(n*n+63)//64
if name=='indexed':
    buf=[]
    for k in range(96):
        buf.append(ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer))
        integ.step(1)
    for k in range(4):
        buf.append(buf[k*20]+np.array([1.75,2.15,1.95])*(k+1))
    np.save('same.npy',np.asarray(buf))
    del ctx
    integ=mm.VerletIntegrator(.002)
    ctx=mm.Context(s,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'1'})
frames=np.load('same.npy')
write=name=='indexed'
original=np.memmap('indexed.bits',mode='w+' if write else 'r',dtype=np.uint64,shape=(len(frames),words))
# Separate double-precision oracle for every 8th frame and all translated frames.
sel=list(range(0,96,8))+[95,96,97,98,99]
oracle=np.memmap('oracle.bits',mode='w+' if write else 'r',dtype=np.uint64,shape=(len(sel),words))
if not write: ref=np.load('reference.npz')
forces=[];energies=[]
out=Path('archive')/('audit_'+name+'.csv')
with out.open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('frame visited active transitions pairs duplicates missing_vs_indexed extra_vs_indexed rms_relative max_force_abs energy_abs missing_vs_fp64 extra_vs_fp64 max_boundary_nm'.split())
    for k,frame in enumerate(frames):
        ctx.setPositions(frame)
        bits=np.ctypeslib.as_array(lib.resetPairs(),shape=(words,))
        stats.fill(0)
        state=ctx.getState(forces=True,energy=True,groups={3})
        v=state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)
        e=state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
        forces.append(v);energies.append(e)
        if write: original[k]=bits
        p=v if write else ref['forces'][k]
        err=np.linalg.norm(v-p)/np.linalg.norm(p)
        em=abs(e-(e if write else ref['energies'][k]))
        count=lambda x:int(np.bitwise_count(x).sum())
        extras=['','','']
        if k in sel:
            exact=oracle[sel.index(k)]
            if write:truth(n,frame.ctypes.data,box.ctypes.data,exc.ctypes.data,len(exc),exact.ctypes.data)
            xor=bits^exact
            diffs=[]
            for j in np.flatnonzero(xor):
                b=int(xor[j])
                while b:
                    i1,i2=divmod(int(j)*64+(b&-b).bit_length()-1,n)
                    delta=frame[i1]-frame[i2]
                    delta-=np.rint(delta/box)*box
                    diffs.append(abs(np.linalg.norm(delta)-1.0))
                    b&=b-1
            extras=[count(exact&~bits),count(bits&~exact),max(diffs,default=0)]
        w.writerow([k,*stats[:3],count(bits),lib.duplicatesFound(),count(original[k]&~bits),
                    count(bits&~original[k]),err,np.max(np.abs(v-p)),em,*extras])
        f.flush()
if write: np.savez('reference.npz',forces=forces,energies=energies)

if name in ('strict','dual','shells','allbins'):np.savez(name+'_audit.npz',forces=forces,energies=energies)
