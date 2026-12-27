"""Check SHA256, constraint errors and aligned C-alpha RMSD every 50 ps."""
from pathlib import Path
import numpy as np,hashlib,csv,json
sys=json.loads(Path('system.json').read_text())
ca=sys['ca']
a,b,d=np.loadtxt('constraints.csv',skiprows=1,delimiter=',',unpack=True)
assert len(a)==sys['constraints']
a,b=a.astype(int),b.astype(int)
with open('geometry.csv','w') as out:
    w=csv.writer(out)
    w.writerow('variant seed ps max_abs_constraint_nm rms_constraint_nm CA_rmsd_nm'.split())
    for p in sorted(Path('.').glob('ns_*_*.json')):
        meta=json.loads(p.read_text())
        hashes={int(r['step']):r['x'] for r in csv.DictReader(p.with_suffix('.csv').open())}
        archive=p.with_suffix('.frames.npz')
        if not archive.exists():
            np.savez_compressed(archive,x=np.array([np.load(p.stem+f'_{k}.npy') for k in range(0,500001,25000)],np.float64))
        frames=np.load(archive)['x'].astype(float)
        assert frames.shape==(21,8867,3)
        for i,x in enumerate(frames):
            assert hashlib.sha256(x.tobytes()).hexdigest()==hashes[25000*i]
            err=np.linalg.norm(x[a]-x[b],axis=1)-d
            u=x[ca]-x[ca].mean(axis=0)
            if i==0:v=u
            l,_,r=np.linalg.svd(u.T@v)
            l[:,-1]*=np.sign(np.linalg.det(l@r))
            rms=np.sqrt(np.sum((u@l@r-v)**2)/len(v))
            w.writerow([meta['variant'],meta['seed'],i*50,max(abs(err)),np.sqrt(np.mean(err**2)),rms])
