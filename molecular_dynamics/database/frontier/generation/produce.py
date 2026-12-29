"""Single-input explicit-solvent correction without access to target trajectories."""
from time import perf_counter as clock
started=clock()
import csv,json,os,sys
from pathlib import Path
import numpy as np
from propose import propose,topology
HERE=Path(__file__).resolve().parent
MD=HERE.parents[2]
sys.path.insert(0,str(MD/'gpu/src'))
from run import context,mm
CA=topology()[1]
GAS=.00831446261815324

def write_rows(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def place(ctx,x):
    ctx.setPositions(x)
    ctx.applyConstraints(1.e-6)
    st=ctx.getState(energy=True,positions=True,forces=True)
    u=st.getPotentialEnergy()._value
    f=st.getForces(asNumpy=True)._value
    peak=float(np.max(np.linalg.norm(f,axis=1)))
    return st.getPositions(asNumpy=True)._value,u,f,peak

def relax(ctx,x0,x,u0,peak0):
    # Capped downhill steps with re-projection. Never consult a trajectory.
    calls=0
    limit=max(12000.,1.6*peak0)
    for attempt in range(4):
        factor=2.**(-attempt)
        cur=place(ctx,x0+factor*(x-x0))
        calls+=1
        if not attempt:
            first=cur[1]
        step=.004
        for j in range(21):
            pos,u,f,m=cur
            if not np.isfinite(u+m):
                break
            if u<=u0+100 and m<=limit:
                return pos,dict(initial_excess=float(first-u0),end_excess=float(u-u0),
                         peak=float(m),attempts=attempt+1,scale=factor,calls=calls)
            if j==20:
                break
            trial=place(ctx,pos+step*f/max(m,1.))
            calls+=1
            if trial[1]<u:
                cur=trial
                step=min(.004,step*1.25)
            else:
                step*=.5
                cur=place(ctx,pos)
                calls+=1
    raise RuntimeError('Projection failed after four charged attempts')

def main(out,arm,seed):
    out.mkdir()
    custom=arm in ('loop','loop40')
    k,steps={'stock':(4,250),'loop':(4,250),'stock40':(4,40),'loop40':(4,40),'pulse':(4,40),'opposite':(4,40),'wide':(4,250),'short':(4,250),'four':(4,1000),'eight':(8,500),
             'replica':(4,1000),'single':(1,4000)}[arm]
    generated=arm in ('stock','loop','stock40','loop40','pulse','opposite','wide','short','four','eight')
    imp=clock()-started
    t=clock()
    os.chdir(MD/'data/v1')
    assert mm.__version__=='8.6.1'
    assert ('OPENMM_PLUGIN_DIR' in os.environ)==custom
    if custom:
        assert os.environ['G_TYPE']=='2' and os.environ['G_LANES']=='1'
    ctx,it,props=context()
    s=ctx.getSystem()
    cons=[s.getConstraintParameters(i) for i in range(s.getNumConstraints())]
    ia,ib,r=zip(*cons)
    ia,ib,d=np.array(ia),np.array(ib),np.array([v._value for v in r])
    dof=3*s.getNumParticles()-len(ia)-3
    s0=ctx.getState(positions=True,forces=True,energy=True)
    x0=s0.getPositions(asNumpy=True)._value
    u0=s0.getPotentialEnergy()._value
    m0=float(np.max(np.linalg.norm(s0.getForces(asNumpy=True)._value,axis=1)))
    init=clock()-t
    if arm in ("opposite","wide"):
        from paired import paired
        xyz,w,meta=paired(x0,CA,64,k,seed)
    elif generated:
        xyz,w,meta=propose(x0,CA,64,k,seed)
    else:
        xyz,w=np.repeat(x0[None],k,axis=0),np.ones(k)/k
        meta=dict(generation_s=0.,selection_s=0.,selected_ids=list(range(k)))
    assert len(w)==k and (w>0).all() and np.isclose(w.sum(),1)
    rows,prep,frames,placed=[],[],[],[]
    correction=integration=readback=0.
    save_steps=np.arange(1,21)*steps//20 if arm=='single' else np.arange(6,11)*steps//10

    for i,cand in enumerate(xyz):
        t=clock()
        ctx.setTime(0.)
        ctx.setStepCount(0)
        if generated:
            x,info=relax(ctx,x0,cand,u0,m0)
        else:
            ctx.setPositions(x0)
            ctx.applyConstraints(1e-6)
            x=x0
            info=dict(initial_excess=0.,end_excess=0.,peak=m0,attempts=1,scale=1.,calls=0)
        placed.append(x)
        vseed=seed*10+i+1
        ctx.setVelocitiesToTemperature(300*mm.unit.kelvin,vseed)
        ctx.applyVelocityConstraints(1.e-6)
        initial=ctx.getState(energy=True)
        u=initial.getPotentialEnergy()._value
        kin=initial.getKineticEnergy()._value
        e0=u+kin
        prepare=clock()-t
        correction+=prepare
        prep.append(dict(i=i,id=meta['selected_ids'][i],velocity_seed=vseed,weight=w[i],
                         initial_u=u,initial_k=kin,prep_s=prepare,**info))
        last=0
        for j in save_steps:
            t=clock()
            it.step(int(j-last))
            st=ctx.getState(positions=True,energy=True)
            a=st.getPositions(asNumpy=True)._value
            u=st.getPotentialEnergy()._value
            kin=st.getKineticEnergy()._value
            elapsed=clock()-t
            integration+=elapsed
            t=clock()
            maxerr=float(np.max(abs(np.linalg.norm(a[ia]-a[ib],axis=1)-d)))
            assert np.isfinite(a).all() and np.isfinite(u+kin) and maxerr<1.e-4
            frames.append(a)
            rows.append(dict(i=i,step=j,ps=j*.002,potential=u,kinetic=kin,
                            temperature_K=2*kin/(GAS*dof),delta_energy=u+kin-e0,
                            max_constraint_nm=maxerr,elapsed_s=elapsed))
            last=j
            readback+=clock()-t
        print(arm,seed,i,prep[-1],rows[-1],flush=True)
    t=clock()
    ww=np.repeat(w/len(save_steps),len(save_steps))
    np.savez_compressed(out/'output.npz',x0=x0,raw=xyz,placed=placed,xyz=frames,weights=ww,start_weights=w,ca=CA)
    write_rows(out/'states.csv',rows)
    write_rows(out/'prepare.csv',prep)
    write_s=clock()-t
    info=dict(arm=arm,seed=seed,props=props,openmm=mm.__version__,initial_u=u0,initial_peak=m0,
              n=64 if generated else k,k=k,steps_per_start=steps,steps=steps*k,total_ps=steps*k*.002,
              imports_s=imp,init_s=init,generation_s=meta['generation_s'],selection_s=meta['selection_s'],
              prepare_s=correction,md_s=integration,audit_s=readback,write_s=write_s,process_inner_s=clock()-started,
              proposal=meta)
    (out/'meta.json').write_text(json.dumps(info,indent=2)+'\n')

if __name__=='__main__':
    main(Path(sys.argv[1]).resolve(),sys.argv[2],int(sys.argv[3]))
