"""Compare atom ordering, exclusion masks and decoded tile contents across three builds."""
import csv
import hashlib
from pathlib import Path
import numpy as np


def read(path):
    with path.open('rb') as f:
        step,fresh,n=np.fromfile(f,'<i4',3)
        state=f.read(12+8867*16+468*(8+128))
        header=np.fromfile(f,'<i4',n)
        ids=np.fromfile(f,'<u2',n*32).reshape(n,32)
        assert not f.read(1) and np.all((header&511)<278) and np.all((0<=header)&(header<1024))
        # Tile allocation is concurrent. Sort whole records, preserving lane order.
        records=np.column_stack((header.astype('<u2'),ids))
        canonical=np.sort(records.view('V66').ravel())
        digest=lambda raw:hashlib.sha256(raw).hexdigest()
        return [step,fresh,n,np.count_nonzero(header&512),digest(state),digest(canonical)]


with open('equivalence.csv','x') as f:
    w=csv.writer(f)
    w.writerow('seed frame mode step fresh tiles paired state_sha256 list_sha256'.split())
    for seed in (101,202):
        for i in range(129):
            path=Path(f'diagnosis/windows_{seed}/{i}.bin')
            control=read(path)
            for mode,root in [('split16','.'),('splitall','splitall'),('packed16','packed16')]:
                result=read(root/path)
                w.writerow([seed,i,mode,*result])
                assert result==control,(seed,i,mode,result,control)
