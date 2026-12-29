"""Public path cases only. Dimensionless C-alpha proxy, not a physical clock."""
import os
for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
          "OMP_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import csv
import json
import hashlib
import platform
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.ndimage import label
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import spsolve
from scipy.special import betaincinv

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT.parents[1] / "a1/v1/results/2026-12-29/run-01/public/split.json"
INPUT = "f37f9402d26c738a6c58725993e25a99c4af2778e22f34d915dba08a0504ccdd"
PLAN = "f40a64a3e4073dad6f2ca55de13d283caa1e61dc891a529d8b1f9c4cfda76c1e"
S = 40
W = S + 1
IJ = np.indices((W,W)).reshape(2,-1).T
MID = {"N": (28,12), "middle": (20,20), "C": (12,28)}
SCENARIOS = (("main",8,6),("tight",5,6),("wide",11,6),("soft",8,2),("stiff",8,12))
TMAX = 2500
BUDGET = 512
TEST = np.arange(24,57,4)
ALPHA = .05 / 36


def rng(*fields):
    return np.random.default_rng(np.random.SeedSequence([20261230, *fields]))


def cases():
    raw = PUBLIC.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == INPUT
    # The archived text is byte-identical to the pre-run protocol. The top-level
    # copy only shortens the relative URL by one directory.
    plan = (ROOT/"frozen/PROTOCOL.md").read_bytes()
    assert hashlib.sha256(plan).hexdigest() == PLAN
    assert (ROOT/"PROTOCOL.md").read_bytes() == plan.replace(b"../../../a1/", b"../../a1/")
    paths = sorted((item for item in json.loads(raw)["cases"] if item["task"]=="path"),
                   key=lambda c:c["id"])
    assert len(paths)==6
    return paths


def align(a,b):
    a = a-a.mean(0)
    b = b-b.mean(0)
    u,_,vt = np.linalg.svd(b.T@a)
    u[:,-1] *= np.linalg.det(u@vt)
    return a,b@u@vt


def rmsd(a,b):
    a,b = align(a,b)
    return np.sqrt(np.sum((a-b)**2)/len(a))


def geometry(a,b,uv):
    w = np.clip((.60-np.linspace(0,1,len(a)))/.20,0,1)
    l = uv[:,0,None]*w+uv[:,1,None]*(1-w)
    x = a+l[:,:,None]*(b-a)
    bonds = np.diff(x,axis=1)
    goal_a,goal_b = (np.linalg.norm(np.diff(x0,axis=0),axis=-1) for x0 in (a,b))
    length = goal_a+.5*(l[:,1:]+l[:,:-1])*(goal_b-goal_a)
    bonds *= (length/np.maximum(np.linalg.norm(bonds,axis=-1),1e-12))[:,:,None]
    x[:,0] = 0
    x[:,1:] = np.cumsum(bonds,axis=1)
    return x-x.mean(axis=1,keepdims=True)


def distances(a,b,x):
    i,j = np.triu_indices(len(a),k=3)
    da,db = (np.linalg.norm(p[i]-p[j],axis=-1) for p in (a,b))
    contacts = (j-i>=4)&(np.minimum(da,db)<=1.0)
    output = np.empty((len(x),5))
    for offset in range(0,len(x),100):
        sl = slice(offset,offset+100)
        part = x[sl]
        adj = np.linalg.norm(np.diff(part,axis=1),axis=-1)
        d = np.linalg.norm(part[:,i]-part[:,j],axis=-1)
        m = np.mean((np.minimum(abs(d-da),abs(d-db))[:,contacts]/.10)**2,axis=1)
        rep = np.sum((np.maximum(0,.38-d)/.025)**2,axis=1)
        output[sl] = np.column_stack([adj.min(1),adj.max(1),d.min(1),m,rep])
    return output.T


def build(a,b):
    x = geometry(a,b,IJ/S)
    amin,amax,dist,m,rep = distances(a,b,x)
    mask = (amin>=.28)&(amax<=.42)&(dist>=.30)
    groups,_ = label(mask.reshape(W,W))
    ok = (groups.ravel()==groups[0,0])&mask
    u,v = (IJ/S).T
    e0 = 32*((u*(1-u))**2+(v*(1-v))**2)+4*m+rep
    e0[~ok] = np.inf
    return x, e0, (u-v)**2, ok


def route(energy, start=(0,0), end=(40,40)):
    """Shortest directed cumulative-cost path. Tie order is fixed."""
    v = np.full((W,W),np.inf)
    path = {}
    for i in range(start[0],end[0]+1):
        for j in range(start[1],end[1]+1):
            if (i,j)==start:
                v[i,j] = energy[i*W+j]
                continue
            opts = [(i-1,j),(i,j-1)]
            prev = min((q for q in opts if min(q)>=0),key=lambda q:v[q])
            v[i,j] = v[prev]+energy[i*W+j]
            path[(i,j)] = prev
    if not np.isfinite(v[end]):
        return None
    now = end
    ids = []
    while now!=start:
        ids.append(now[0]*W+now[1])
        now = path[now]
    return np.array([start[0]*W+start[1]]+ids[::-1])


def metropolis(energy,ok):
    src = np.arange(len(ok))
    xy = IJ[:,None,:]+np.array([[1,0],[-1,0],[0,1],[0,-1]])
    dst = xy[:,:,0]*W+xy[:,:,1]
    dst = np.where(((xy>=0)&(xy<=S)).all(2),dst,src[:,None])
    dst = np.where(ok[:,None]&ok[dst],dst,src[:,None])
    e = np.where(ok,energy,0)
    acc = np.exp(np.minimum(0,e[:,None]-e[dst]))
    p = np.where(dst==src[:,None],0,acc/4)
    row = np.repeat(src,4)
    T = csr_matrix((p.ravel(),(row,dst.ravel())),shape=(len(src),len(src)))
    T.setdiag(1-p.sum(1))
    T.eliminate_zeros()
    mass = np.exp(-energy)
    return dst,acc,T,mass/mass.sum()


def cores(radius):
    return IJ.max(1)<=radius,IJ.min(1)>=S-radius


def exact(T,ok,A,B):
    trans = ok&~(A|B)
    K = eye(trans.sum(),format="csr")-T[trans][:,trans]
    q = np.zeros(len(ok))
    q[B&ok] = 1
    q[trans] = spsolve(K,(T@q)[trans])
    residual = np.max(abs((T@q-q)[trans]))
    assert residual<1e-10 and q.min()>=-1e-10 and q.max()<=1+1e-10
    return np.clip(q,0,1),residual


def fire(start,n,gen,dst,acc,A,B):
    """All paths include rejected proposals. No direction preference."""
    state = np.repeat(start,n)
    when = np.zeros(len(state),dtype=np.int16)
    outcome = B[state].astype(np.int8)-A[state].astype(np.int8)
    live = np.flatnonzero(outcome==0)
    for t in range(1,TMAX+1):
        if not len(live):
            break
        s = state[live]
        direction = gen.integers(4,size=len(s))
        accepted = gen.random(len(s)) < acc[s,direction]
        new = np.where(accepted,dst[s,direction],s)
        state[live] = new
        outcome[live] = B[new].astype(np.int8)-A[new].astype(np.int8)
        done = outcome[live]!=0
        when[live[done]] = t
        live = live[~done]
    when[live] = TMAX
    return outcome.reshape(-1,n),when.reshape(-1,n)


def stats(out,t):
    n = len(out)
    a,b = np.count_nonzero(out<0),np.count_nonzero(out>0)
    pending = n-a-b
    lo = betaincinv(b,n-b+1,ALPHA) if b else 0.
    hi = 1-betaincinv(a,n-a+1,ALPHA) if a else 1.
    return dict(n=n,A=a,B=b,pending=pending,lo=b/n,hi=(n-a)/n,
                ci_lo=lo,ci_hi=hi,passed=int(pending<=n/10 and lo>=.35 and hi<=.65),
                steps=int(t.sum()),median_capped=float(np.median(t)))


def category(ids):
    # 0 = N-terminal lead, 1 = neither, 2 = C-terminal lead.
    d = IJ[ids,0]-IJ[ids,1]
    return np.where(d>=8,0,np.where(d<=-8,2,1))


def channels(pi,dst,acc,q,A,B,gen):
    i = np.arange(len(pi))[:,None]
    jumps = np.where(dst==i,0,acc/4)
    balance = pi[:,None]*jumps*(q[dst]-q[:,None])
    cross = (IJ.sum(1)[:,None]==S-1)&(IJ[dst].sum(2)==S)
    flux = balance[cross]
    weights = np.bincount(category(dst[cross]),weights=flux,minlength=3)
    entrance = pi[:,None]*jumps*q[dst]*A[:,None]
    capacity = entrance.sum()
    assert capacity>0 and np.isclose(capacity,flux.sum(),rtol=1e-8,atol=1e-14)
    initial = gen.choice(entrance.size,BUDGET,p=entrance.ravel()/capacity)
    states = dst.ravel()[initial].copy()
    first = np.full(BUDGET,-1,dtype=np.int16)
    last = first.copy()
    trans = jumps*q[dst]
    cdf = np.cumsum(trans,axis=1)
    norm = cdf[:,-1,None]
    cdf = cdf/np.where(norm==0,1,norm)
    live = np.arange(BUDGET)
    for _ in range(50000):
        if not live.size:
            break
        s = states[live]
        assert np.all(norm[s]>0)
        d = (gen.random(len(s))[:,None]>=cdf[s]).sum(1)
        y = dst[s,d]
        assert not A[y].any()
        states[live] = y
        at = IJ[y].sum(1)==S
        k = live[at]
        last[k] = y[at]
        unset = first[k]<0
        first[k[unset]] = last[k[unset]]
        live = live[~B[y]]
    done = B[states]
    assert np.all(first[done]>=0)
    f,l = category(first[done]),category(last[done])
    counts = np.bincount(3*f+l,minlength=9).reshape(3,3)
    info = dict(capacity=capacity,backflow=-np.minimum(flux,0).sum()/capacity,
                incomplete=int((~done).sum()),same=int((f==l).sum()))
    for j,k in enumerate(MID):
        info["flux_"+k] = weights[j]/capacity
        info["first_"+k] = counts[j].sum()
        info["last_"+k] = counts[:,j].sum()
        info["retain_"+k] = counts[j,j]/max(1,counts[j].sum())
        for h,m in enumerate(MID):
            info[k+"_to_"+m] = counts[j,h]
    return info,np.stack([first,last,done.astype(np.int16)])


def paths(case,a,b,x,e,tables,arrays):
    ID = case["id"]
    result = {}
    for lane,mid in list(MID.items())+[("free",None)]:
        if mid is not None:
            first,second = route(e,end=mid),route(e,start=mid)
            p = None if first is None or second is None else np.r_[first,second[1:]]
        else:
            p = route(e)
        if p is None:
            tables["failures"].append(dict(case=ID,where=lane))
            continue
        key = ID+"_"+lane
        arrays[key+"_index"] = p
        arrays[key+"_xyz"] = x[p]
        uv = IJ[p]/S
        query = np.linspace(0,2*S,case["length"])
        fine = np.column_stack([np.interp(query,np.arange(len(p)),col) for col in uv.T])
        arrays[key+"_display"] = geometry(a,b,fine)
        d = np.concatenate([x[p],arrays[key+"_display"]])
        amin,amax,pair,_,_ = distances(a,b,d)
        tables["geometry"].append(dict(case=ID,route=lane,energy_sum=e[p].sum(),
            highest=e[p].max(),middle_u=uv[S,0],middle_v=uv[S,1],
            adjacent_min=amin.min(),adjacent_max=amax.max(),nonlocal_min=pair.min(),
            strict_bad_nodes=int((amin[:len(p)]<.34).sum()),
            strict_bad_display=int((amin[len(p):]<.34).sum()),
            bad=int(((amin<.28)|(amax>.42)|(pair<.30)).sum()),
            end_residual_nm=float(np.max(abs(d[-1]-b))),
            max_step_rmsd_nm=max(rmsd(u,v) for u,v in zip(x[p[:-1]],x[p[1:]]))))
        if lane in MID:
            result[lane] = p
    return result


def run_one(index,case,tables,arrays):
    ID = case["id"]
    a,b = align(np.array(case["a_nm"]),np.array(case["b_nm"]))
    x,e,diff,ok = build(a,b)
    if not ok[-1]:
        tables["failures"].append(dict(case=ID,where="disconnected"))
        return
    panels = paths(case,a,b,x,e+6*diff,tables,arrays)
    mids = {k:x[i*W+j] for k,(i,j) in MID.items()}
    distances_mid = {"gap_"+k+"_"+m:rmsd(mids[k],mids[m]) for k,m in
                     [("N","C"),("N","middle"),("C","middle")]}
    tables["cases"].append(dict(case=ID,target=case["target"],nominal_interval_ps=case["interval_ps"],
                                display_frames=case["length"],n_ca=len(a),rmsd_nm=rmsd(a,b),
                                valid=len(x[ok]),**distances_mid))
    selected = {}
    for h,(scenario,radius,J) in enumerate(SCENARIOS):
        key = ID+"_"+scenario
        A,B = cores(radius)
        dst,acc,T,pi = metropolis(e+J*diff,ok)
        if scenario=="main":
            for j,(name,p) in enumerate(panels.items()):
                outs,times = fire(p[TEST],96,rng(index,1,0,j),dst,acc,A,B)
                arrays[key+"_"+name+"_pilot"] = np.stack([outs,times])
                scores = []
                for node,out,t in zip(TEST,outs,times):
                    row = stats(out,t)
                    estimate = (row["lo"]+row["hi"])/2
                    scores.append((abs(estimate-.5),row["pending"],abs(node-S),node))
                    tables["pilot"].append(dict(case=ID,route=name,node=node,site=p[node],**row))
                selected[name] = int(min(scores)[-1])
        # The selected site is frozen before the exact solution or held-out trials.
        q,residual = exact(T,ok,A,B)
        arrays[key+"_q"] = q
        for j,(name,p) in enumerate(panels.items()):
            node = selected[name]
            site = p[node]
            out,t = fire([site],BUDGET,rng(index,2,h,j,node),dst,acc,A,B)
            arrays[key+"_"+name+"_shots"] = np.stack([out[0],t[0]])
            row = stats(out[0],t[0])
            estimate = .5*(row["lo"]+row["hi"])
            miss = max(0,row["lo"]-q[site],q[site]-row["hi"])
            tables["holdout"].append(dict(case=ID,scenario=scenario,route=name,node=node,site=site,
                u=IJ[site,0]/S,v=IJ[site,1]/S,radius=radius/S,J=J,q_exact=q[site],
                residual=residual,abs_mid_error=abs(estimate-q[site]),distance_to_band=miss,
                covered=int(row["ci_lo"]<=q[site]<=row["ci_hi"]),**row))
        info,journeys = channels(pi,dst,acc,q,A,B,rng(index,3,h))
        arrays[key+"_cross"] = journeys
        passed = (info["incomplete"]==0 and distances_mid["gap_N_C"]>=.025 and
                  all(info["first_"+s]>=.10*BUDGET and info["retain_"+s]>=.80 for s in ["N","C"]))
        tables["channels"].append(dict(case=ID,scenario=scenario,separated=int(passed),**info))
    for name in panels:
        data = [r for r in tables["holdout"] if r["case"]==ID and r["route"]==name]
        order = {r["scenario"]:r["q_exact"] for r in data}
        main = order["main"]
        dr = max(abs(order[k]-main) for k in ("tight","wide"))
        dj = max(abs(order[k]-main) for k in ("soft","stiff"))
        tables["sensitivity"].append(dict(case=ID,route=name,**order,
                   max_core_change=dr,max_J_change=dj,sensitive=int(max(dr,dj)>.10)))
    print(ID,selected,len(x[ok]),flush=True)


def run():
    w,c = time.perf_counter(),time.process_time()
    data = cases()
    tables = {name:[] for name in ("cases","geometry","pilot","holdout","channels",
                                   "sensitivity","failures")}
    arrays = {}
    for i,case in enumerate(data):
        run_one(i,case,tables,arrays)
    folder = ROOT/"results"
    folder.mkdir(exist_ok=True)
    for name,rows in tables.items():
        fields = list(rows[0]) if rows else ["case","where"]
        with (folder/(name+".csv")).open("w",encoding="utf8",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    np.savez_compressed(folder/"observations.npz",**arrays)
    metadata = dict(source=INPUT,protocol=PLAN,script=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        rows={k:len(v) for k,v in tables.items()},cpu_core_s=time.process_time()-c,
        wall_s=time.perf_counter()-w,device="CPU",gpu_device_s=0,
        platform=platform.platform(),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        trials=sum(r["n"] for group in ("pilot","holdout") for r in tables[group]),
        proposals=sum(r["steps"] for group in ("pilot","holdout") for r in tables[group]),
        conditioned_paths=BUDGET*len(tables["channels"]))
    (folder/"cost.json").write_text(json.dumps(metadata,indent=2)+"\n")
    print(metadata)


if __name__=="__main__":
    run()
