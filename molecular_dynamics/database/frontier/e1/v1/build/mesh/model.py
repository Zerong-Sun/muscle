"""Offline BCC adapter. See upstream/LICENSE and README.md."""
import ctypes as ct
import json
import os
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial

HERE = Path(__file__).resolve().parent
V16 = HERE.parents[2]/'gpu/diagnosis/results/v16'
S = json.loads((HERE/'sites.json').read_text())
L = np.asarray(S['box'])
Q = np.array(S['q']+[-.834, .417, .417]*S['tip3p'])
LJ = np.int32(S['lj']+[1, 0, 0]*S['tip3p'])
EX = np.int32(S['exceptions']+[[i+a,i+b] for i in range(584,len(Q),3)
                              for a,b in [(0,1),(0,2),(1,2)]])
assert len(Q)==8867 and abs(Q.sum())<1e-10
WATER = (Q[584:] @ Q[584:]) / (Q@Q)
K = 138.93545764438198
os.environ["ACEMD_BCC_COMPOSED_NEAR"]="0"
lib = ct.CDLL(os.environ["MESH_LIB"])
D = np.ctypeslib.ndpointer(np.float64,flags=('C_CONTIGUOUS','ALIGNED'))
I = np.ctypeslib.ndpointer(np.int32,flags=('C_CONTIGUOUS','ALIGNED'))
lib.design.argtypes = [D,I,ct.c_double,ct.c_double,ct.c_int,D,D]
lib.assign.argtypes = [ct.c_int,ct.c_int,D,D,D,I,D,D,D]
lib.assign.restype = lib.design.restype = None
lib.near.argtypes = [ct.c_int,D,D,D,I,I,ct.c_int,ct.c_int,D,D,D,D,D]
lib.near.restype = ct.c_double


class Model:
    def __init__(self, shape, rc, order=2, water=WATER):
        self.rc = rc
        self.n = n = np.asarray(shape,dtype=np.int32)
        self.name = 'x'.join(map(str,n))+f'_{rc:.3f}_C{order}'
        assert np.all(n%2==0) and np.all(n<=64) and 0 < rc <= 1.
        self.c = np.empty(15)
        g = np.empty((2,n[0],n[1],n[2]//2+1))
        lib.design(L,n,rc,water,order,self.c,g)
        self.a = Chebyshev(self.c[:8],domain=[0.,1.]).convert(kind=Polynomial).coef
        assert abs(self.a.sum()-.5)<1e-10 and abs(self.a@np.arange(8)+.25)<1e-10
        # Each Nyquist wrap flips the parity of the aliases.
        ix,iy,iz = np.ogrid[:n[0],:n[1],:n[2]//2+1]
        for z in (0,n[2]//2):
            swap = (ix[:,:,0]==n[0]//2)^(iy[:,:,0]==n[1]//2)^(z>0)
            a = g[:, :, :, z]
            mirror = a[:, (-ix[:,:,0])%n[0], (-iy[:,:,0])%n[1]]
            a[:] = (a+np.where(swap,mirror[::-1],mirror))/2
        phase = sum(np.where(i>m//2, i-m, i)/m for i,m in zip((ix,iy,iz),n))
        # The 1/2 gather factor and NumPy inverse FFT normalization are folded in.
        factor = K*n.prod()/4
        self.diag = factor*(g[0]+g[1])
        self.off = factor*(g[0]-g[1])*np.exp(-1j*np.pi*phase)
        self.self_energy = K*(Q@Q)*self.c[13]

    def reciprocal(self,x):
        mesh = np.zeros((2,*self.n))
        f = np.zeros_like(x)
        args = (len(Q),x,Q,L,self.n,self.c)
        lib.assign(0,*args,mesh,f)
        assert np.max(np.abs(mesh.sum(axis=(1,2,3)))) < 1e-9
        a,b = np.fft.rfftn(mesh,axes=(1,2,3))
        v = np.array([self.diag*a + self.off*b, self.diag*b + self.off.conj()*a])
        pot = np.ascontiguousarray(np.fft.irfftn(v,axes=(1,2,3)))
        lib.assign(1,*args,pot,f)
        return f, self.self_energy+.5*np.sum(mesh*pot)


def delta(x, models, *, raw=False):
    n = len(models)
    f = np.zeros((n+1,len(Q),3))
    e = np.zeros(n)
    pairs = np.zeros((n,3))
    old = lib.near(len(Q),x,Q,L,LJ,EX,len(EX),n,np.array([m.rc for m in models],float),
             np.stack([m.a for m in models]),f,e,pairs)
    if raw:
        return f[1:]+f[0],e+old,pairs
    return f[1:],e,pairs


def inputs():
    x = np.load(V16/'held.npz')
    a = dict(np.load(V16/'eval_large.npz'))
    t = dict(np.load(V16/'truth.npz'))
    assert len(x['x']) == 24 and list(x['steps']) == [250,1250]
    return x['x'],np.repeat(x['seeds'],2),a,t
