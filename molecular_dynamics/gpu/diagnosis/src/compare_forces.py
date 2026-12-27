"""Check the effect of skipping on the same 21 sets of input coordinates."""
import csv
import hashlib
import numpy as np

prefix='wg128-narrow-dual-wide-center-motion-rank-'
with np.load(prefix+'splitall.npz') as ref, open('force_pairs.csv','x') as out:
    w=csv.writer(out)
    w.writerow('ps mode force_sha256 control_sha256 max_delta_kJ_mol_nm energy_kJ_mol control_energy_kJ_mol'.split())
    digest=lambda a:hashlib.sha256(a.tobytes()).hexdigest()
    force=ref['force']
    for mode in ('split16','packed16'):
        with np.load(prefix+mode+'.npz') as new:
            for i,f in enumerate(new['force']):
                w.writerow([50*i,mode,digest(f),digest(force[i]),np.abs(f-force[i]).max(),
                            new['energy'][i],ref['energy'][i]])
