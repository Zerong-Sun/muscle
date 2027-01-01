def proposals(g, rng):
    import numpy as np
    from model import align, norm
    a=g.a
    n=len(a)
    i=np.arange(n)
    gap=abs(i[:,None]-i)
    dist=norm(a[:,None]-a)
    density=((dist<.90)&(gap>=4)).sum(1)
    smooth=np.convolve(density,np.ones(5)/5,'same')
    weight=(1+smooth)**-5
    weight[:4]=weight[-4:]=0
    groups=32
    centers=np.searchsorted(np.cumsum(weight/weight.sum()),(np.arange(groups)+rng.random(groups))/groups)
    family=np.repeat(np.arange(groups),64//groups)
    center=centers[family]
    width=rng.integers(4,9,groups)[family]
    left=np.maximum(center-width,0)
    right=np.minimum(center+width,n-1)
    u=np.clip((i[None]-left[:,None])/(right-left)[:,None],0,1)
    shape=np.sin(np.pi*u)**1.5
    def unit(x):
        return x/np.maximum(norm(x)[...,None],1e-10)
    axis=unit(a[right]-a[left])
    radial=a[None]-a[left,None]
    tangent=np.cross(axis[:,None],radial)
    lever=np.cross(tangent,axis[:,None])
    angle=(rng.uniform(.50,2.32,groups)*rng.choice([-1,1],groups))[family]+rng.normal(0,.17,64)
    theta=angle[:,None,None]*shape[...,None]**0.07
    turn=tangent*np.sin(theta)+lever*(np.cos(theta)-1)
    inward=unit(a.mean(0)-a[center])
    move=align(a+turn,a)-a
    size=np.sqrt((norm(move[:,3:-3])**2).mean(1))
    amp=rng.uniform(0.148,0.185,64)
    radius=0.158+(0.189-0.158)*(amp-.148)/(.185-.148)
    smooth=move.copy()
    smooth[:,1:-1]=.5*move[:,1:-1]+.25*(move[:,:-2]+move[:,2:])
    move=(1-0.3)*move+0.3*smooth
    size=np.sqrt((norm(move[:,3:-3])**2).mean(1))
    move*=np.minimum(radius/np.maximum(size,.001),2.5)[:,None,None]
    x=a+move+0.022*(a.mean(0)-a)+0.1*shape[...,None]*inward[:,None]
    # Restrict reinforcement to nearby changed contacts of this same segment.
    ci,cj=g.core
    mask=(cj-ci>=6)&(((g.d0>=.55)&g.native)|((g.d0>=.83)&(g.d0<=1.28)))
    ci,cj,d0=ci[mask],cj[mask],g.d0[mask]
    init=norm(x[:,ci]-x[:,cj])
    sign=np.where(d0<=.77,1.,-1.)
    involvement=np.maximum(shape[:,ci],shape[:,cj])
    score=(init-.80)*sign-.45*abs(d0-.80)+.08*involvement
    # Prefer reachable closing pairs on opposite sides of the moving boundary.
    cross=np.abs(shape[:,ci]-shape[:,cj])
    score+=(0.11+0.16)*cross*(sign<0)
    score[(sign<0)&(init>.94)]=-100
    score[involvement<.1]=-100
    best=np.argsort(-score,axis=1)[:,:6]
    rows,cols=np.where(np.take_along_axis(score,best,axis=1)>.03)
    ix=best[rows,cols]
    edge_u,edge_v=ci[ix],cj[ix]
    goal=np.where(sign[ix]>0,1.03,.62)
    # Restore local distances and relieve compressed contacts by simultaneous
    # geometric projections. No dynamics or extra proposal draws.
    q, r = np.triu_indices(n, 3)
    close = norm(a[q] - a[r]) < 1.65
    q, r = q[close], r[close]
    a1 = norm(a[1:] - a[:-1])
    a2 = norm(a[2:] - a[:-2])
    a3 = norm(a[3:] - a[:-3])
    for k in range(32):
        if k in (0, 12):
            v = x[:, q] - x[:, r]
            h, p = np.where(np.einsum("...i,...i->...", v, v) < 0.50**2)
            b, c = q[p], r[p]
        step = np.zeros_like(x)
        for span, ref, weight in ((1, a1, 0.32), (2, a2, 0.14), (3, a3, 0.09 if k < 24 else 0.00)):
            if not weight:
                continue
            d = x[:, span:] - x[:, :-span]
            correction = weight * d * (1 - ref / np.maximum(norm(d), 1e-12))[..., None]
            step[:, span:] -= correction
            step[:, :-span] += correction
        d = x[h, b] - x[h, c]
        dr = 0.3 * d * np.maximum(0, 0.36 / np.maximum(norm(d), 1e-12) - 1)[:, None]
        np.add.at(step, (h, b), dr)
        np.add.at(step, (h, c), -dr)

        if k < 21:
            link = x[rows,edge_u]-x[rows,edge_v]
            size = np.maximum(norm(link),1e-12)
            error = sign[ix]*np.minimum(0.,sign[ix]*(size-goal))
            shift = 0.05*link*(error/size)[:,None]
            np.add.at(step,(rows,edge_u),-shift)
            np.add.at(step,(rows,edge_v),shift)
            # Move the flanking beads gently in the same direction.
            for offset, taper in ((1,.65),(-1,.65),(2,.30),(-2,.30)):
                np.add.at(step,(rows,edge_u+offset),-shift*taper)
                np.add.at(step,(rows,edge_v+offset),shift*taper)
        x += step
        if k in (5,13,21,25):
            dx=align(x,a)-a
            length=np.sqrt((norm(dx[:,3:-3])**2).mean(1))
            factor=np.clip(radius/np.maximum(length,.001),.93,1.12)
            x=a+dx*factor[:,None,None]
    return align(x, a)
