"""Save constraint targets and indices for offline geometry checks. No integration."""
import ctypes as c
import os, json, csv
from pathlib import Path
from openmm import app,unit as u
import openmm as mm
g=app.GromacsGroFile('warm.gro')
t=app.GromacsTopFile('topol.top',periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.environ['GMX_INC'])
s=t.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True,removeCMMotion=True,ewaldErrorTolerance=1e-5)
ca=[a.index for a in t.topology.atoms() if a.name=='CA']
assert len(ca)==35
info=(c.c_uint*2)(); c.CDLL(None).mach_timebase_info(info)
fields=dict(particles=s.getNumParticles(),constraints=s.getNumConstraints(),ca=ca,timebase=info[:])
for f in s.getForces():
    for a in ['getNumBonds','getNumAngles','getNumTorsions','getNumExceptions']:
        if hasattr(f,a):fields[a[6:]]=getattr(f,a)()
with open('constraints.csv','w') as out:
    w=csv.writer(out);w.writerow(['a','b','target_nm'])
    for k in range(s.getNumConstraints()):
        a,b,d=s.getConstraintParameters(k)
        w.writerow([a,b,d.value_in_unit(u.nanometer)])
Path('system.json').write_text(json.dumps(fields,indent=2)+'\n')
