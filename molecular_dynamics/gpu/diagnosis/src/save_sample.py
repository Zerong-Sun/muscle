"""Export seed 101's first window with nonzero velocities, including later positions for verification."""
from pathlib import Path
import numpy as np

folder=Path('diagnosis/windows_101')
frames=[]
for i in range(7,14):
    with open(folder/f'{i}.bin','rb') as f:
        step,new,n=np.fromfile(f,'<i4',3)
        assert (step,new,n)==(i-1,int(i==7),9052)
        box=np.fromfile(f,'<f4',3)
        frames.append(np.fromfile(f,'<f4',8867*4).reshape(-1,4))
        f.seek(468*(8+128),1)
        x=np.fromfile(f,'<i4',n)
        y=np.fromfile(f,'<u2',32*n).reshape(n,32)
        assert not f.read(1)
        if i==7:
            L,X,Y=box,x,y
        else:
            assert all(np.array_equal(a,b) for a,b in ((L,box),(X,x),(Y,y)))
velm=np.fromfile(folder/'7.vel','<f4').reshape(8867,4)
assert np.any(velm[:,:3])
np.savez_compressed('motion.npz',seed=101,step=np.arange(6,13),box=L,X=X,Y=Y,velm=velm,posq=frames)
