"""Remove variant-specific initial constraint projection and half-step velocities."""
from pathlib import Path
import numpy as np
import csv,hashlib,subprocess,sys
from bench import env
fast='wg128-narrow-dual-wide'
if len(sys.argv)==1:
    for v in ['init','stock',fast,fast+'-center']:
        subprocess.run([sys.executable,__file__,v],check=True,env=env(v if v!='init' else 'stock'))
    with open('matched.csv','w') as out:
        w=csv.writer(out)
        w.writerow(['variant','seed','ps','x_sha256','v_sha256','slope_kJ_mol_ns','residual_rms_kJ_mol'])
        hashes=set()
        for v in ['stock',fast,fast+'-center']:
            p=Path('matched_'+v)
            h=p.with_suffix('.txt').read_text().split()
            hashes.add(tuple(h))
            t,y=np.loadtxt(p.with_suffix('.csv'),skiprows=1,delimiter=',',unpack=True)
            x=t/1000
            line=np.polyfit(x,y,1)
            w.writerow([v,101,x[-1]*1000,*h,line[0],np.std(y-np.polyval(line,x))])
        assert len(hashes)==1
else:
    from run import context, u
    v=sys.argv[1]
    ctx,integ,_=context()
    def get():
        state=ctx.getState(positions=True,velocities=True)
        return (state.getPositions(asNumpy=True)._value,state.getVelocities(asNumpy=True)._value)
    if v=='init':
        ctx.setVelocitiesToTemperature(300*u.kelvin,101)
        ctx.applyVelocityConstraints(1e-6)
        x,y=get()
        np.savez_compressed('shared.npz',x=x,v=y)
    else:
        values=np.load('shared.npz')
        ctx.setPositions(values['x'])
        ctx.setVelocities(values['v'])
        p=Path('matched_'+v)
        p.with_suffix('.txt').write_text(' '.join(hashlib.sha256(np.ascontiguousarray(z).tobytes()).hexdigest() for z in get()))
        with p.with_suffix('.csv').open('w') as out:
            w=csv.writer(out);w.writerow(['ps','total'])
            for k in range(0,25001,250):
                if k:integ.step(250)
                st=ctx.getState(energy=True)
                w.writerow([k*.002,st.getPotentialEnergy()._value+st.getKineticEnergy()._value])
