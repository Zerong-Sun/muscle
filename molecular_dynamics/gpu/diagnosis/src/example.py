"""Create a compact NumPy example with coordinates, actual tiles and geometric truth."""
from pathlib import Path
import sys
import numpy as np

def get(path):
    with open(path,'rb') as f:
        def read(t,*shape):
            return np.fromfile(f,dtype=t,count=np.prod(shape)).reshape(shape)
        step,fresh,n=read('<i4',3)
        L=read('<f4',3)
        x=read('<f4',8867,4)[:,:3].copy()
        exc=read('<i4',468,2)
        flags=read('<u4',468,32)
        X=read('<i4',n)
        Y=read('<u2',n,32)
        assert not f.read(1)
    masks=np.empty(Y.shape,dtype=np.uint32)
    for k in range(0,n,128):
        sl=slice(k,k+128)
        a=X[sl,None]*32+np.arange(32)
        b=Y[sl].astype(int)
        d=x[np.minimum(a,8866)][:,None].astype(float)-x[np.minimum(b,8866)][:,:,None]
        d-=np.rint(d/L)*L
        yes=((d*d).sum(axis=-1)<1)&(a[:,None,:]<8867)&(b[:,:,None]<8867)
        masks[sl]=(yes.astype(np.uint32)<<np.arange(32,dtype=np.uint32)).sum(axis=-1)
    return dict(step=step,fresh=fresh,xyz=x,box=L,X=X,Y=Y,mask=masks,exc=exc,flags=flags)

if __name__=='__main__':
    src=Path('diagnosis')
    out=Path(sys.argv[1])
    np.savez_compressed(out/'sample.npz',**get(src/'live_101/0.bin'))
    frames=[]
    for i in range(129):
        if i==1:continue # duplicate initial position
        a=get(src/f'windows_101/{i}.bin')
        if i and a['fresh']:break
        if frames:
            for k in ('X','Y','box','exc','flags'):
                assert np.array_equal(a[k],frames[0][k])
        frames.append(a)
    np.savez_compressed(out/'window.npz',**{
        k:np.stack([f[k] for f in frames]) if k in ('xyz','mask','step','fresh') else v
        for k,v in frames[0].items()})
