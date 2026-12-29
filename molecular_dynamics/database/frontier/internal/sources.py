"""Export single input and independent held-out trajectories from the pinned mdCATH data."""
from pathlib import Path
import csv,sys
import numpy as np
import h5py
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'sampling'))
import extract

def save(domain,f,out):
    with h5py.File(f) as h:
        data=h[domain]
        pdb=data['pdbProteinAtoms'][()].decode()
        lines=[l for l in pdb.splitlines() if l.startswith(('ATOM','HETATM'))]
        ca=[k for k,l in enumerate(lines) if l[12:16].strip()=='CA']
        assert len(ca)==int(data.attrs['numResidues'])
        x=np.array([[float(l[j:j+8]) for j in (30,38,46)] for l in lines])
        refs=np.array([data[f'320/{r}/coords'][:400][:,ca] for r in range(5)],float)
        assert refs.shape==(5,400,len(ca),3)
        assert np.isfinite(refs).all() and np.linalg.norm(np.diff(refs,axis=2),axis=3).max()<4.5
        with np.load(HERE.parent/'sampling/observations.npz') as obs:
            i,j=obs[domain+'_ij'].astype(int)-1
            assert np.allclose(obs[domain+'_r'],np.linalg.norm(x[ca][i]-x[ca][j],axis=1))
            bits=np.unpackbits(obs[domain+'_bits'][0],count=len(i),axis=-1)
            distances=np.linalg.norm(refs[:,:,i]-refs[:,:,j],axis=3)
            assert not np.any((bits!=(distances<8))&(abs(distances-8)>1.e-5))
        out.mkdir(exist_ok=True)
        psf=data['psf'][()].decode()
        atoms=psf.split('!NATOM')[1].splitlines()[1:len(lines)+1]
        assert all(a.split()[4]==l[12:16].strip() for a,l in zip(atoms,lines))
        text=psf.split('!NBOND')[1].split('!')[0].splitlines()[1:-1]
        bonds=np.array(' '.join(text).split(),dtype=int).reshape(-1,2)-1
        keep=(bonds<len(lines)).all(1)
        assert not np.any((bonds<len(lines)).any(1)&~keep)
        np.savetxt(out/(domain+'.bonds'),bonds[keep],fmt='%d')
        (out/(domain+'.pdb')).write_text(pdb)
        np.savez_compressed(out/(domain+'.npz'),initial=x[ca]/10,refs=refs/10)
        print(domain,len(ca),len(lines),lines[0],lines[-1],flush=True)
if __name__=='__main__':
    source,out=map(Path,sys.argv[1:3])
    source.mkdir(exist_ok=True)
    extract.CACHE=source
    for row in csv.DictReader(open(HERE.parent/'sampling/source.csv')):
        if len(sys.argv)>3 and row['domain'] not in sys.argv[3:]:
            continue
        save(row['domain'],extract.checked_file(row),out)
