"""Single-input generation, pilot and budgeted continuation. No target data read."""
from time import perf_counter as now
start=now()
from pathlib import Path
import sys,json
import numpy as np
from system_md import create,HERE
import torsions,closure
sys.path.append(str(HERE.parent/'generation'))
from produce import relax
GAS=.00831446261815324

def plan(w,a,b,pilot,fixed):
    # Proxy for per-stratum standard deviation, using only one trial displacement.
    i,j=np.triu_indices(a.shape[1],4)
    def soft(x):
        r=np.linalg.norm(x[:,i]-x[:,j],axis=-1)
        return 1/(1+np.exp(np.clip((r-.8)/.035,-60,60)))
    df=soft(b)-soft(a)
    aligned=np.stack([torsions.align(y,x,np.arange(len(x))) for x,y in zip(a,b)])
    d2=((aligned-a)**2).sum(2)
    v=.25+(df**2).sum(1)/len(i)/.02**2
    v+=.5*(d2[:,3:-3].mean(1)+d2[:,[0,1,2,-3,-2,-1]].mean(1))/.025**2
    score=w*np.sqrt(v)
    if fixed: score=np.ones_like(w)
    # At least 2 pilot lengths per representative, 5 on average.
    slots=6*len(w)*score/score.sum()
    counts=np.floor(slots).astype(int)
    counts[np.argsort(counts-slots,kind='stable')[:6*len(w)-counts.sum()]]+=1
    steps=pilot*2+counts*(pilot//2)
    assert steps.sum()==len(w)*5*pilot
    return steps,v

def run(data,out,name,op,seed):
    folder=out/name
    mode=op.split('_')[0]
    assert mode in ('plain','fixed','adaptive','tiny','bridge','moment','fast','eight','cover','elastic','quick','cross')
    k=8 if mode in ('eight','cover','cross') else 4
    pilot=10 if mode in ('tiny','fast','quick') else 160//k
    warm=None if name=='villin' else np.load(folder/'prep.npz')['x0']
    top,ctx,it,props=create(data,name,seed,warm)
    ca=np.array([a.index for a in top.atoms() if a.name=='CA'])
    sysmd=ctx.getSystem()
    nc=sysmd.getNumConstraints()
    ndof=3*top.getNumAtoms()-nc-3*int(any(type(f).__name__=='CMMotionRemover' for f in sysmd.getForces()))
    st=ctx.getState(positions=True,forces=True,energy=True)
    x0=st.getPositions(asNumpy=True)._value
    u0=st.getPotentialEnergy()._value
    peak0=np.linalg.norm(st.getForces(asNumpy=True)._value,axis=1).max()
    setup=now()-start
    t=now()
    if mode=='plain':
        raw=np.tile(x0,(k,1,1))
        w=np.full(k,1/k)
        meta=dict(generation_s=0.,selection_s=0.,coverage={},selected=[],rotatable_count=None)
    else:
        fn=torsions.propose if mode=='bridge' else closure.propose
        if mode=='cross':
            import crossing
            raw,w,meta=crossing.propose(top,x0,64,k,seed)
        elif mode in ('moment','fast','cover','elastic','quick'):
            from moment import exchange,cover
            raw,w,meta=fn(top,x0,64,k,seed,selector=cover if mode=='cover' else exchange,elastic=mode in ('elastic','quick'))
        else:
            raw,w,meta=fn(top,x0,64,k,seed)
    proposals=now()-t
    placed,pilots,vel,info=[],[],[],[]
    prepare=trial=0.
    for i,x in enumerate(raw):
        t=now()
        ctx.setStepCount(0)
        ctx.setTime(0.)
        z,record=relax(ctx,x0,x,u0,peak0)
        placed.append(z)
        info.append(record)
        ctx.setVelocitiesToTemperature(300. if name=='villin' else 320.,seed*10+i+1)
        ctx.applyVelocityConstraints(1.e-6)
        prepare+=now()-t
        t=now()
        it.step(pilot)
        st=ctx.getState(positions=True,velocities=True,energy=True)
        pilots.append(st.getPositions(asNumpy=True)._value)
        vel.append(st.getVelocities(asNumpy=True)._value)
        trial+=now()-t
    t=now()
    steps,v=plan(w,np.array(placed)[:,ca],np.array(pilots)[:,ca],pilot,mode in ('plain','fixed'))
    allocation=now()-t
    t=now()
    xyz,u,temp=[],[],[]
    for i,m in enumerate(steps):
        ctx.setPositions(pilots[i])
        ctx.setVelocities(vel[i])
        ctx.setStepCount(pilot)
        ctx.setTime(pilot*.002)
        for l in np.diff(np.linspace(pilot,m,6,dtype=int)):
            it.step(int(l))
            st=ctx.getState(positions=True,energy=True)
            xyz.append(st.getPositions(asNumpy=True)._value)
            u.append(st.getPotentialEnergy()._value)
            temp.append(2*st.getKineticEnergy()._value/(GAS*ndof))
    md=now()-t
    t=now()
    assert np.isfinite(xyz).all() and np.isfinite([u,temp]).all()
    constraints=[sysmd.getConstraintParameters(i) for i in range(nc)]
    i,j,d=zip(*constraints)
    a=np.array(xyz)
    diff=np.abs(np.linalg.norm(a[:,i]-a[:,j],axis=-1)-np.array([r._value for r in d]))
    audit=now()-t
    t=now()
    np.savez_compressed(folder/(op+'.npz'),ca=ca,x0=x0,raw=raw,placed=placed,pilot=pilots,xyz=a,
                        weights=np.repeat(w/5,5),start_weights=w)
    save=now()-t
    res=dict(name=name,op=op,seed=seed,steps=int(steps.sum()),n=top.getNumAtoms(),nca=len(ca),props=props,
             setup_s=setup,proposals_s=proposals,prepare_s=prepare,pilot_s=trial,allocation_s=allocation,
             md_s=md,audit_s=audit,save_s=save,pilot_steps=pilot,per_state=steps.tolist(),risk=v.tolist(),
             weights=w.tolist(),max_constraint_nm=float(diff.max()),potential=u,temperature_K=temp,
             potential0=u0,projection=info,meta=meta)
    (folder/(op+'.json')).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3],sys.argv[4],int(sys.argv[5]))
