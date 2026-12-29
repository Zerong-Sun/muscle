"""Single-structure bridge-torsion proposals. No target trajectories."""
import time
import numpy as np


def norm(a):
    return np.sqrt(np.einsum('...j,...j->...',a,a))


def graph(top, omit_ss=False):
    atoms = list(top.atoms())
    adj = [set() for a in atoms]
    for a,b in top.bonds():
        if omit_ss and a.name==b.name=="SG":
            continue
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)
    def part(root,skip=None):
        seen = {root}
        queue = [root]
        for t in queue:
            for j in adj[t]:
                if j not in seen and (t,j)!=skip:
                    queue.append(j)
                    seen.add(j)
        return seen
    res = [{a.name:a.index for a in r.atoms()} for r in top.residues()]
    res = [r for r in res if {'CA','C','N'} <= r.keys()]
    ca = np.array([r['CA'] for r in res],dtype=int)
    if len(ca)<4:
        raise ValueError("Expected at least four connected amino acids")
    protein = part(ca[0])
    if not set(ca)<=protein:
        raise ValueError("Expected a single covalently connected chain")
    ext = set(range(len(atoms)))-protein
    groups = []
    while ext:
        g = part(next(iter(ext)))
        groups.append(sorted(g))
        ext.difference_update(g)
    p = np.array(sorted(protein))
    local = np.full(len(atoms),-1,int)
    local[p] = np.arange(len(p))
    heavy = np.array([j for j,i in enumerate(p) if getattr(atoms[i].element,'symbol','')!='H'])
    axes = []
    for i,r in enumerate(res):
        for kind,a,b in [('phi',r['N'],r['CA']),('psi',r['CA'],r['C'])]:
            if kind=='phi' and (not i or res[i-1]['C'] not in adj[a]): continue
            if kind=='psi' and (i+1==len(res) or res[i+1]['N'] not in adj[b]): continue
            if b not in adj[a]: continue
            moved = part(b,(b,a))
            if a in moved: continue  # alternate path through ring or crosslink
            axes.append((i,kind,local[a],local[b],local[sorted(moved)]))
    if not axes: raise ValueError("No bridge backbone torsions available")
    return p,local[ca],heavy,axes,groups


def align(y,x,ca):
    a,b = y[ca].mean(0),x[ca].mean(0)
    u,_,v = np.linalg.svd((y[ca]-a).T@(x[ca]-b))
    u[:,-1] *= np.sign(np.linalg.det(u@v))
    return (y-a)@(u@v)+b


def proposal_pool(x,ca,axes,n,seed):
    rng = np.random.default_rng(seed)
    p = x[ca]
    rho = (norm(p[:,None]-p)<.85).sum(1)
    rids = np.array([a[0] for a in axes])
    edge = np.minimum(rids,len(ca)-1-rids)
    out,info = [],[]
    for t in range((n+1)//2):
        family = ('loop','concerted','end','concerted')[t%4]
        if family=='end':
            ids = np.flatnonzero((edge>0)&(edge<=max(1,len(ca)//10)))
            if not len(ids): ids = np.arange(len(axes))
            pivot = rng.choice(ids)
            use = np.array([pivot])
        else:
            ids = np.flatnonzero(edge>=max(2,len(ca)//6))
            if not len(ids): ids = np.arange(len(axes))
            prob = 1/rho[rids[ids]].astype(float)**(2 if family=='loop' else 0)
            pivot = rng.choice(ids,p=prob/prob.sum())
            width = 3 if family=='loop' else 5
            use = np.flatnonzero(abs(rids-rids[pivot])<=width)
        # Minimize first-order rigid motion beyond the local window. Each
        # column is the translational and angular response to a unit twist.
        angle = rng.standard_normal(len(use))
        if len(use)>=8:
            cols = []
            for h in use:
                _,_,a,b,_ = axes[h]
                unit = (x[b]-x[a])/norm(x[b]-x[a])
                cols.append(np.r_[unit,np.cross(unit,p[rids[pivot]]-x[a])])
            mat = np.array(cols).T
            angle -= np.linalg.pinv(mat)@(mat@angle)
        angle *= np.deg2rad(rng.uniform(9,27))/max(abs(angle).max(),1e-10)
        for sign in (1,-1):
            if len(out)>=n: break
            alpha = sign*angle
            for trial in range(12):
                y = x.copy()
                for h,z in zip(use,alpha):
                    _,_,a,b,side = axes[h]
                    axis = y[b]-y[a]
                    axis /= norm(axis)
                    u = y[side]-y[a]
                    y[side] += np.sin(z)*np.cross(axis,u)+(1-np.cos(z))*((u@axis)[:,None]*axis-u)
                y = align(y,x,ca)
                maximum = norm(y-x).max()
                if maximum<=.30: break
                alpha *= .7
            if maximum>.30: raise RuntimeError('unbounded motion')
            out.append(y)
            info.append(dict(family=family,center=int(rids[pivot]),sign=sign,
                             turns=[[int(axes[h][0]),axes[h][1],float(np.rad2deg(z))] for h,z in zip(use,alpha)]))
    return np.stack(out),info


def clashes(x,pool,heavy):
    # A <=0.30 nm displacement cannot bring a pair initially >0.84 below 0.24.
    h = x[heavy]
    bad = np.zeros(len(pool))
    worst = bad.copy()
    for a in range(0,len(h),128):
        d = norm(h[a:a+128,None]-h)
        i,j = np.nonzero((d>.22)&(d<.84))
        ok = i+a<j
        i,j = i[ok],j[ok]
        for b in range(0,len(i),2048):
            u,v = i[b:b+2048],j[b:b+2048]
            div = norm(pool[:,heavy[u+a]]-pool[:,heavy[v]])
            loss = np.maximum(0,np.minimum(d[u,v],.24)-div)
            bad += np.square(loss/.025).sum(1)
            worst = np.maximum(worst,loss.max(1))
    return bad,worst


def propose(topology,x0,n,k,seed):
    """Return k coordinates in nm, quadrature weights and JSON-safe diagnostics."""
    return _propose(topology,x0,n,k,seed)


def _propose(topology,x0,n,k,seed,builder=None,selector=None):
    start = time.perf_counter()
    x0 = np.asarray(x0,float)
    if not (1<=k<=n and x0.shape==(topology.getNumAtoms(),3) and np.isfinite(x0).all()):
        raise ValueError('Invalid shape, coordinate or candidate count')
    p,ca,heavy,axes,groups = graph(topology,omit_ss=builder is not None)
    x = x0[p]
    if builder is None:
        pool,info = proposal_pool(x,ca,axes,n,seed)
    else:
        pool,info = builder(x,ca,axes,n,seed,p)
    t = time.perf_counter()
    bad,worst = clashes(x,pool,heavy)
    z = pool[:,ca]
    i,j = np.triu_indices(len(ca),4)
    r = norm(z[:,i]-z[:,j])
    native = norm(x[ca[i]]-x[ca[j]])<.8
    soft = 1/(1+np.exp(np.clip((r-.8)/.035,-80,80)))
    # Contact changes + signed Cartesian motion after full backbone alignment.
    feature = np.c_[soft,.35*(r<.8),((z-x[ca])/.32).reshape(n,-1)]
    g = feature@feature.T
    dist = np.sqrt(np.maximum(0,g.diagonal()[:,None]+g.diagonal()[None]-2*g))
    np.fill_diagonal(dist,0)
    costs = dist + .18*np.log1p(bad)[None,:] + 12*(worst[None,:]>.05)
    chosen = []
    best = np.full(n,np.inf)
    for a in range(k):
        # Reserve the first slots for internal families when feasible.
        loss = np.square(np.minimum(best[:,None],costs)).mean(axis=0)
        if a==0 or (a==1 and k>=4):
            internal = np.array([d['family']!='end' for d in info]) & (worst<=.05)
            internal[chosen] = False
            if internal.any(): loss[~internal]=np.inf
        loss[chosen] = np.inf
        win = int(np.argmin(loss))
        chosen.append(win)
        best = np.minimum(best,costs[:,win])
    assign = dist[:,chosen].argmin(axis=1)
    assign[chosen] = np.arange(k)
    weights = np.bincount(assign,minlength=k).astype(float)/n
    if selector is not None:
        chosen,weights = selector(z,r,bad,worst,chosen)
    xyz = np.broadcast_to(x0,(k,*x0.shape)).copy()
    xyz[:,p] = pool[chosen]
    if groups:
        ref = np.array([a[0] for a in groups])
        delta = x0[ref,None]-x[ca]
        box = topology.getPeriodicBoxVectors()
        if box is not None:
            from openmm import unit
            L = np.array(box.value_in_unit(unit.nanometer),float)
            delta -= np.rint(delta@np.linalg.inv(L))@L
        w = np.exp(-norm(delta)**2/(2*.34**2))
        w /= w.sum(1,keepdims=True)+.02
        shift = w@(z[chosen]-x[ca])
        atom = np.concatenate(groups)
        xyz[:,atom] += np.repeat(shift,[len(g) for g in groups],axis=1)
    items = []
    for a,h in enumerate(chosen):
        d = norm(z[h]-x[ca])
        items.append(dict(info[h],id=h,weight=float(weights[a]),ca_rms_nm=float(np.sqrt((d*d).mean())),
                          ca_max_nm=float(d.max()),clash_score=float(bad[h]),max_compression_nm=float(worst[h]),
                          opened=int((native&(r[h]>=.8)).sum()),closed=int((~native&(r[h]<.8)).sum())))
    pool_rmsf = np.sqrt(z.var(0).sum(-1))
    selected_rmsf = np.sqrt(weights@(norm(z[chosen]-np.einsum('i,ijk->jk',weights,z[chosen]))**2))
    coverage = dict(pool_ca_rmsf_nm=pool_rmsf.tolist(),selected_ca_rmsf_nm=selected_rmsf.tolist(),
                    pool_mean_rmsf_nm=float(pool_rmsf.mean()),selected_mean_rmsf_nm=float(selected_rmsf.mean()),
                    pool_changing_pairs=int(np.count_nonzero((r<.8).any(0)&(r>=.8).any(0))),
                    selected_changing_pairs=int(np.count_nonzero((r[chosen]<.8).any(0)&(r[chosen]>=.8).any(0))),
                    severe_in_pool=int((worst>.05).sum()))
    return xyz,weights,dict(n=int(n),k=int(k),seed=int(seed),selected_ids=chosen,selected=items,coverage=coverage,
                generation_s=t-start,selection_s=time.perf_counter()-t,rotatable_count=len(axes),
                proposal_weights=('equal mass moment matching' if selector else 'nearest representative count, not equilibrium probabilities'))
