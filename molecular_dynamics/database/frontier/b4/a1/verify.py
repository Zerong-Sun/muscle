"""Exact entrance/exit law for the surrogate; no conditioning on an imposed waypoint."""
import routes as m
import csv
import hashlib
import json
import time
from contextlib import contextmanager
import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import splu, spsolve

PLAN = "e02ac115469a055ac5e5d4dd825b5b19e5696679d72d074fdb7c73ec4abada22"
R = m.ROOT/"results"


@contextmanager
def grid(k):
    old = m.S,m.W,m.IJ
    try:
        m.S,m.W = k,k+1
        m.IJ = np.indices((k+1,k+1)).reshape(2,-1).T
        yield
    finally:
        m.S,m.W,m.IJ = old


def read(name):
    with (R/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def inverse(T,active):
    return eye(active.sum(),format="csc")-T[active][:,active].tocsc()


def section_law(T,pi,q,A,B,ok):
    """Return the joint law for first and last visits to the same separator."""
    s = m.IJ.sum(1)==m.S
    interior = ok&~(A|B)
    section = s&interior
    idx = np.flatnonzero(section)
    off = interior&~s
    ab = np.column_stack([A,B]).astype(float)
    ab[off] = spsolve(inverse(T,off),(T@ab)[off])
    a,b = (T@ab)[idx].T
    # Solve only the columns required for the separator Green matrix.
    k = np.flatnonzero(section[interior])
    rhs = np.zeros((interior.sum(),len(k)))
    rhs[k,np.arange(len(k))] = 1
    G = splu(inverse(T,interior)).solve(rhs)[k]
    joint = (pi[idx]*a)[:,None]*G*b[None,:]
    cap = pi[A]@(T@q)[A]
    assert np.allclose(G@b,q[idx],atol=1e-10,rtol=0)
    assert np.allclose(G@a,1-q[idx],atol=1e-10,rtol=0)
    assert np.isclose(joint.sum(),cap,rtol=1e-9,atol=1e-14)
    d = m.IJ[idx,0]-m.IJ[idx,1]
    groups = np.where(d>=m.S//5,0,np.where(d<=-m.S//5,2,1))
    tags = np.eye(3)[groups]
    reduced = (tags.T@joint@tags)/cap
    assert np.isclose(reduced.sum(),1) and reduced.min()>-1e-12
    return reduced,abs(joint.sum()/cap-1)


def measurements(case,ord_grid,scenario,r,J,rows,mc,gap,e0,diff,ok):
    if scenario=="double_only":
        e0 = np.where(ok,32*np.sum(((m.IJ/m.S)*(1-m.IJ/m.S))**2,axis=1),np.inf)
    _,_,T,pi = m.metropolis(e0+J*diff,ok)
    A,B = m.cores(r*ord_grid)
    q,res = m.exact(T,ok,A,B)
    exact,delta = section_law(T,pi,q,A,B,ok)
    points = np.array([[round(float(t[u])*m.S) for u in ("u","v")] for t in rows])
    sites = points[:,0]*m.W+points[:,1]
    err = np.max(np.abs(q[sites]-np.array([float(t["q_exact"]) for t in rows])))
    initial = exact.sum(1)
    retain = exact.diagonal()/initial
    sep = int(gap>=.025 and np.all(initial[[0,2]]>=.10) and np.all(retain[[0,2]]>=.80))
    result = dict(case=case,scenario=scenario,grid=m.W,separated=sep,capacity_relative_error=delta,
                  residual=res,max_q_change=err,tv="",mc_match="",pending_expected="",pending_observed="")
    for i,k in enumerate(m.MID):
        result["first_"+k] = initial[i]
        result["retain_"+k] = retain[i]
        result["q_"+k] = q[sites[i]]
        for j,h in enumerate(m.MID):
            result[k+"_to_"+h] = exact[i,j]
    if mc:
        assert err<1e-10
        observed = np.array([[int(mc[i+"_to_"+j]) for j in m.MID] for i in m.MID])/m.BUDGET
        assert int(mc["incomplete"])==0
        result["tv"] = np.abs(observed-exact).sum()/2
        result["mc_match"] = int(int(mc["separated"])==sep)
        transient = ok&~(A|B)
        P = T[transient][:,transient]
        survival = np.ones(transient.sum())
        for _ in range(m.TMAX):
            survival = P@survival
        pending = np.zeros(len(ok))
        pending[transient] = survival
        result["pending_expected"] = pending[sites].sum()*m.BUDGET
        result["pending_observed"] = sum(int(t["pending"]) for t in rows)
    return result


def run():
    start,cpu = time.perf_counter(),time.process_time()
    assert hashlib.sha256((m.ROOT/"REVIEW.md").read_bytes()).hexdigest()==PLAN
    raw = read("holdout")
    mc = {(r["case"],r["scenario"]):r for r in read("channels")}
    record = []
    for case in m.cases():
        ID = case["id"]
        a,b = m.align(np.array(case["a_nm"]),np.array(case["b_nm"]))
        for n in [1,2]:
            with grid(40*n):
                x,e0,diff,ok = m.build(a,b)
                gap = m.rmsd(x[n*(m.W*28+12)],x[n*(m.W*12+28)])
                tests = list(m.SCENARIOS)+[("double_only",8,6)] if n==1 else [("dense",8,6)]
                for label,r,J in tests:
                    base = label if (ID,label) in mc else "main"
                    rows = [t for t in raw if t["case"]==ID and t["scenario"]==base]
                    record.append(measurements(ID,n,label,r,J,rows,mc.get((ID,label)),gap,e0,diff,ok))
    with (R/"review.csv").open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(record[0]))
        writer.writeheader()
        writer.writerows(record)
    meta = dict(script=hashlib.sha256(m.Path(__file__).read_bytes()).hexdigest(),plan=PLAN,
                wall_s=time.perf_counter()-start,cpu_core_s=time.process_time()-cpu,gpu_device_s=0)
    (R/"review_cost.json").write_text(json.dumps(meta,indent=2)+"\n")
    print(meta)


if __name__=="__main__":
    run()
