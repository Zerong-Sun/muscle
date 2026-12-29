"""A Gaussian on backbone angles conditioned on linearized contact and disulfide geometry."""
import numpy as np
from torsions import norm

def root(chain,ca):
    # dx_i/dtheta_k for all alpha carbons, as world-axis infinitesimal rotations.
    x=chain.x[ca]
    cross=np.cross(chain.u,x[:,None]-chain.x[chain.a])
    moving=chain.depth[ca,None]>np.arange(len(chain.a))
    dx=cross*moving[:,:,None]
    i,j=np.triu_indices(len(x),2)
    r=norm(x[i]-x[j])
    keep=r<1.0
    i,j,r=i[keep],j[keep],r[keep]
    jac=np.einsum('ikd,id->ik',dx[i]-dx[j],(x[i]-x[j])/r[:,None])
    # Nullspace removes the four first-order constraints at every disulfide.
    eig,U=np.linalg.eigh((chain.project+chain.project.T)/2.)
    U=U[:,eig>.5]
    J=jac@U
    H=np.eye(U.shape[1])/.20**2+(J.T@J)/.055**2
    L=np.linalg.cholesky(H)
    return np.linalg.solve(L,U.T).T

def draw(chain,ca,rng,n):
    M=root(chain,ca)
    out=[]
    for _ in range((n+1)//2):
        z=M@rng.normal(size=M.shape[1])
        z*=min(1.,np.deg2rad(24.)/max(abs(z).max(),1.e-9))
        # Use some of the remaining displacement allowance on alternate pairs.
        if _%2:
            from torsions import align
            x=chain.x
            extent=norm(align(chain.coords(z),x,ca)-x).max()
            z*=min(1.7,.275/max(extent,.001),np.deg2rad(28.)/max(abs(z).max(),1e-9))
        out.append(z)
    return out
