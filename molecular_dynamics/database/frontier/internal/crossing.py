"""Input-only proposals targeting both sides of the 0.8 nm contact surface."""
import time
import numpy as np
import closure,elastic,torsions as tor,moment

def motions(chain,ca,rng,n):
    M=elastic.root(chain,ca)
    x=chain.x[ca]
    i,j=np.triu_indices(len(ca),4)
    d=tor.norm(x[i]-x[j])
    near=(d>=.65)&(d<.95)
    i,j,d=i[near],j[near],d[near]
    dx=np.cross(chain.u,x[:,None]-chain.x[chain.a])
    dx*= (chain.depth[ca,None]>np.arange(len(chain.a)))[:,:,None]
    A=np.einsum('lkd,ld->lk',dx[i]-dx[j],(x[i]-x[j])/d[:,None])@M
    # Displace a pair across the surface by 0.035 nm, in whitened angle coordinates.
    target=.8+np.where(d<.8,.035,-.035)-d
    order=rng.permutation(len(i))
    out=[]
    for t in range(n):
        # Group targets in random packs, hardest distance first. Add up to four
        # compatible directions without perturbing previously assigned distances.
        if t and t%len(i)==0: order=rng.permutation(len(i))
        a=t%len(i)
        ids=order[a::n]
        ids=ids[np.argsort(-abs(target[ids]))]
        ids=np.r_[ids,rng.permutation(len(i))[:10]]
        z=rng.normal(size=M.shape[1])*.42
        basis=[]
        used=[]
        for h in ids:
            row=A[h].copy()
            for b in basis: row-=b*(b@row)
            scale=np.linalg.norm(row)
            if scale<.008: continue
            amount=(target[h]-A[h]@z)/scale
            if basis and abs(amount)>3.: continue
            basis.append(row/scale)
            z+=np.clip(amount,-5.,5.)*basis[-1]
            used.append([int(i[h]),int(j[h])])
            if len(used)==4: break
        theta=M@z
        theta*=min(1.,np.deg2rad(30.)/max(abs(theta).max(),1e-8))
        extent=tor.norm(tor.align(chain.coords(theta),chain.x,ca)-chain.x).max()
        theta*=min(1.,.28/max(.001,extent))
        out.append((theta,used))
    return out

def propose(top,x0,n,k,seed,capture=None):
    start=time.perf_counter()
    bridges=[]
    for a,b in top.bonds():
        if a.name==b.name=='SG':
            def cb(s):
                return next(t.index for t in s.residue.atoms() if t.name=='CB')
            bridges.append([cb(a),a.index,b.index,cb(b)])
    overhead=time.perf_counter()-start
    def build(x,ca,axes,n,seed,p):
        rng=np.random.default_rng(seed)
        chain=closure.Chain(x,axes,np.searchsorted(p,bridges).reshape(-1,4))
        pool,items=[],[]
        for theta,targets in motions(chain,ca,rng,n):
            y,z,err,shrinks,it=chain.solve(theta,ca)
            pool.append(y)
            items.append(dict(family='crossing',targets=targets,closure_nm=err,shrinks=shrinks,fallback=it<0))
        return np.stack(pool),items
    def select(z,r,bad,worst,initial):
        if capture is not None: capture(z,r,bad,worst,initial)
        return moment.exchange(z,r,bad,worst,initial,penalty=1.5,hard=True)
    x,w,meta=tor._propose(top,x0,n,k,seed,builder=build,selector=select)
    meta['generation_s']+=overhead
    meta['coverage'].update(disulfides=len(bridges),closure_max_nm=max(q['closure_nm'] for q in meta['selected']),
                            fallback_count=sum(q['fallback'] for q in meta['selected']))
    return x,w,meta
