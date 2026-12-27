"""Independent O(N^2) check of the cutoff and LJ lane counts for the archived orthorhombic snapshot."""
import sys
import numpy as np
with open('snap.dat') as f:
    header=f.readline().split()
    n,m=map(int,header[:2])
    box=np.array(header[2:],dtype=float)
    params=np.loadtxt(f,max_rows=n)
    a,b=np.loadtxt(f,dtype=int).T
assert len(a)==m
x=params[:,:3]
lj=params[:,5]!=0
# Avoid a global N x N matrix.
count=ljcount=0
for start in range(0,n,64):
    end=min(n,start+64)
    diff=x[start:end,None,:]-x[None,:,:]
    diff-=np.rint(diff/box)*box
    keep=(np.einsum('ijk,ijk->ij',diff,diff)<1)&(np.arange(start,end)[:,None]<np.arange(n))
    i,j=np.minimum(a,b),np.maximum(a,b)
    mask=(i>=start)&(i<end)
    keep[i[mask]-start,j[mask]]=False
    count+=int(keep.sum())
    ljcount+=int((keep & lj[start:end,None] & lj[None,:]).sum())
print('Double-precision distance test:',count,ljcount)
blocks=np.loadtxt(sys.argv[1],delimiter=',',skiprows=1,dtype=int)
print('SIMD active lanes:',blocks[:,5:].sum(axis=0))
