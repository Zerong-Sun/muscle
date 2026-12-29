"""Constrained backbone torsions for single chains with disulfides. NumPy only."""
import time
import numpy as np
if __package__:
    from . import torsions as tor
else:
    import torsions as tor
norm = tor.norm


class Chain:
    def __init__(self,x,axes,bridges):
        self.x = x
        self.a,self.b = np.array([[a,b] for _,_,a,b,_ in axes]).T
        self.u = self.directions(x)
        ux,uy,uz = self.u.T
        zero = np.zeros(len(axes))
        self.K = np.stack([zero,-uz,uy,uz,zero,-ux,-uy,ux,zero],axis=1).reshape(-1,3,3)
        self.K2 = self.K@self.K
        # Each atom experiences a prefix of the chain's rotations. The
        # transient cut affects only the search tree, not the real topology.
        moved = np.zeros((len(axes),len(x)),int)
        for j,(_,_,_,_,side) in enumerate(axes):
            moved[j,side] = 1
        self.depth = moved.sum(0)
        if not np.all(moved[:-1]>=moved[1:]):
            raise ValueError('Torsion axes are not nested')
        self.bridges = bridges
        self.i = bridges[:,[1,0,1,0]].ravel()
        self.j = bridges[:,[2,2,3,3]].ravel()
        self.sign = (moved[:,self.i]-moved[:,self.j]).T
        self.target = norm(x[self.i]-x[self.j])
        self.orientation = self.hand(x)
        j = self.jac(x)
        self.project = np.eye(len(axes))-np.linalg.pinv(j,rcond=1e-9)@j
        self.reg = np.eye(len(j))*1e-12

    def directions(self,x):
        d = x[self.b]-x[self.a]
        return d/norm(d)[:,None]

    def hand(self,x):
        a,b,c,d = x[self.bridges].transpose(1,0,2)
        return np.einsum('ij,ij->i',np.cross(a-b,c-b),d-c)

    def jac(self,y):
        d = y[self.i]-y[self.j]
        # Derivative of each cross-distance under world-axis rotations.
        lever = y[self.i,None]-y[self.a]
        v = np.cross(self.directions(y),lever)
        return self.sign*np.einsum('ijk,ik->ij',v,d/norm(d)[:,None])

    def coords(self,angles):
        z = angles[:,None,None]
        rot = np.eye(3)+self.K*np.sin(z)+self.K2*(1-np.cos(z))
        prefix = np.empty((len(rot)+1,3,3))
        prefix[0] = np.eye(3)
        for i,r in enumerate(rot):
            prefix[i+1] = prefix[i]@r
        translation = np.zeros((len(prefix),3))
        translation[1:] = np.cumsum(np.einsum('ijk,ik->ij',prefix[:-1]-prefix[1:],self.x[self.a]),axis=0)
        return np.einsum('ijk,ik->ij',prefix[self.depth],self.x)+translation[self.depth]

    def solve(self,angles,ca):
        for shrink in range(6):
            z = angles*.65**shrink
            for it in range(9):
                y = self.coords(z)
                err = norm(y[self.i]-y[self.j])-self.target
                if abs(err).max(initial=0.) < 2e-9:
                    y = tor.align(y,self.x,ca)
                    if (norm(y-self.x).max() <= .30 and
                            np.all(self.hand(y)*self.orientation>=0)):
                        return y,z,float(abs(err).max(initial=0.)),shrink,it
                    break
                jac = self.jac(y)
                dz = jac.T@np.linalg.solve(jac@jac.T+self.reg,err)
                if abs(dz).max()>.35: break
                z -= dz
        return self.x.copy(),np.zeros_like(angles),0.,6,-1


def propose(topology,x0,n,k,seed,selector=None,elastic=False):
    start = time.perf_counter()
    bridges = []
    for a,b in topology.bonds():
        if a.name==b.name=='SG':
            cb = lambda s: next(t.index for t in s.residue.atoms() if t.name=='CB')
            bridges.append([cb(a),a.index,b.index,cb(b)])
    if not bridges and not elastic:
        return tor._propose(topology,x0,n,k,seed,selector=selector)
    overhead = time.perf_counter()-start
    summary = {}
    def build(x,ca,axes,n,seed,p):
        rng = np.random.default_rng(seed)
        chain = Chain(x,axes,np.searchsorted(p,bridges).reshape(-1,4))
        if elastic:
            from elastic import draw
            correlated = draw(chain,ca,rng,n)
        rids = np.array([r for r,*_ in axes])
        interior = (rids>0)&(rids<len(ca)-1)
        pool,info = [],[]
        for t in range((n+1)//2):
            if elastic:
                pivot,angles = None,correlated[t]
            else:
                pivot = int(rng.integers(1,len(ca)-1))
                width = (2.5,6.,len(ca))[t%3]
                impulse = rng.normal(size=len(axes))*np.exp(-.5*((rids-pivot)/width)**2)*interior
                angles = chain.project@impulse
                angles *= np.deg2rad(rng.uniform(7.,19.))/max(1e-8,abs(angles).max())
            for sign in [1,-1]:
                if len(pool)==n: break
                y,z,err,shrink,it = chain.solve(sign*angles,ca)
                pool.append(y)
                info.append(dict(family='elastic' if elastic else ('local_ss','window_ss','global_ss')[t%3],center=pivot,
                        sign=sign,turns=[[int(r),kind,float(np.rad2deg(u))]
                        for u,(r,kind,*_) in zip(z,axes) if abs(u)>1e-10],
                        closure_nm=err,shrinks=shrink,iterations=it,fallback=it<0))
        pool = np.array(pool)
        rms = np.sqrt(np.mean(norm(pool[:,ca]-x[ca])**2,axis=1))
        summary.update(disulfides=len(bridges),free_directions=round(np.trace(chain.project)),
                closure_max_nm=max(t['closure_nm'] for t in info),
                fallback_count=sum(t['fallback'] for t in info),
                useful_count=int((rms>=.005).sum()),useful_min_ca_rms_nm=.005)
        return pool,info
    xyz,w,meta = tor._propose(topology,x0,n,k,seed,builder=build,selector=selector)
    meta['generation_s'] += overhead
    meta['coverage'].update(summary)
    meta['coverage']['selected_useful'] = sum(t['ca_rms_nm']>=.005 for t in meta['selected'])
    return xyz,w,meta
