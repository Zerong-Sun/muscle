"""Compare the same plugin with the delayed tile test enabled or disabled."""
import csv
from pathlib import Path
import hashlib
import numpy as np

v='wg128-narrow-dual-wide-center-motion-rank-tierfusel'

def digest(a):
    return hashlib.sha256(a).hexdigest()

def frame(path):
    with path.open('rb') as f:
        step,fresh,n=np.fromfile(f,'<i4',3)
        xyz=f.read(12+8867*16+468*(8+128))
        header=np.fromfile(f,'<i4',n)
        ids=np.fromfile(f,'<u2',n*32).reshape(n,32)
        assert not f.read(1) and np.all((header&511)<278) and np.all((0<=header)&(header<2048))
        assert np.all((header>>10)==header[0]>>10)
        # Ignore the order of independent whole tiles allocated by GPU atomics.
        records=np.column_stack(((header&1023).astype('<u2'),ids))
        key=digest(np.sort(records.view('V66').ravel()).tobytes())
        return [step,fresh,n,int(header[0]>>10),np.count_nonzero(header&512),digest(xyz),key]

with open('identity.csv','x') as f:
    w=csv.writer(f)
    w.writerow('seed frame mode step fresh tiles expanded late state_sha256 list_sha256'.split())
    for seed in (101,202):
        for i in range(129):
            path=Path(f'diagnosis/windows_{seed}/{i}.bin')
            ref=frame('tierall'/path)
            for mode in ('tierall','tier'):
                row=frame(mode/path)
                w.writerow([seed,i,mode,*row])
                assert row==ref,(seed,i,mode)

with np.load(v+'.npz') as a,np.load(v+'all.npz') as b,open('force_pairs.csv','x') as f:
    w=csv.writer(f)
    w.writerow('ps force_sha256 control_sha256 max_delta_kJ_mol_nm energy_kJ_mol control_energy_kJ_mol'.split())
    for i,(left,right) in enumerate(zip(a['force'],b['force'])):
        w.writerow([i*50,digest(left.tobytes()),digest(right.tobytes()),np.abs(left-right).max(),
                    a['energy'][i],b['energy'][i]])
        assert np.array_equal(left,right)
