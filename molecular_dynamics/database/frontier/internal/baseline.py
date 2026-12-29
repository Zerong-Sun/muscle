"""Run common preparation and local short-time controls on OpenCL."""
from time import perf_counter as now
start=now()
from pathlib import Path
import sys,json
import numpy as np
from system_md import create

def run(data,out,name,op,seed):
    folder=out/name
    folder.mkdir(exist_ok=True,parents=True)
    warm=None if op=='prep' else np.load(folder/'prep.npz')['x0']
    top,ctx,it,props=create(data,name,seed,warm)
    ca=np.array([a.index for a in top.atoms() if a.name=='CA'])
    init=now()-start
    ctx.setVelocitiesToTemperature(320.,seed)
    ctx.applyVelocityConstraints(1.e-6)
    t=now()
    if op=='prep':
        it.setFriction(10.)
        it.step(200)
        st=ctx.getState(positions=True,energy=True)
        x0=st.getPositions(asNumpy=True)._value
        assert np.isfinite(x0).all()
        np.savez_compressed(folder/'prep.npz',x0=x0,ca=ca)
        e=[st.getPotentialEnergy()._value]
        steps=200
    else:
        xyz,e=[],[]
        steps=5000
        for i in range(50):
            it.step(steps//50)
            st=ctx.getState(energy=True,positions=True)
            e.append(st.getPotentialEnergy()._value)
            xyz.append(st.getPositions(asNumpy=True)._value)
        assert np.isfinite(xyz).all()
        np.savez_compressed(folder/(op+'.npz'),xyz=xyz,ca=ca)
    assert np.isfinite(e).all()
    result=dict(name=name,op=op,seed=seed,steps=steps,n=top.getNumAtoms(),nca=len(ca),props=props,
                init_s=init,integrate_output_s=now()-t,potential=e)
    (folder/(op+'.json')).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3],sys.argv[4],int(sys.argv[5]))
