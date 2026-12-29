"""Single-start Villin proposals. Uses no archived trajectory or target observables."""
from pathlib import Path
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
BOX = np.array([4.91630, 4.59810, 3.88690])  # fixed orthorhombic input, nm
CAP = .17


def norm(d):
    return np.sqrt(np.einsum('...i,...i->...',d,d))


def mic(d):
    return d - BOX*np.rint(d/BOX)


def topology():
    text = (ROOT/'data/v1/topol_Protein.itp').read_text()
    def rows(name):
        table = text.split('[ '+name+' ]')[1].split('[')[0]
        return [s.split() for line in table.splitlines() if (s:=line.split(';')[0].strip())]
    atoms = rows('atoms')
    heavy = [i for i,a in enumerate(atoms) if not a[1].startswith('H')]
    ca = [i for i,a in enumerate(atoms) if a[4]=='CA']
    bonds = np.array([(int(a)-1,int(b)-1) for a,b,*_ in rows('bonds')])
    assert len(atoms)==582 and len(ca)==35
    return heavy,ca,bonds.T


def generate(x,ca,bonds,n,seed):
    rng = np.random.default_rng(seed)
    p = x[ca]
    i,j = np.triu_indices(len(p),1)
    dr = mic(p[i]-p[j])
    r = norm(dr)
    # Directional harmonic springs with a stiffer backbone.
    use = r < 1.25
    b = np.zeros((len(i),len(p),3))
    unit = dr/r[:,None] * np.where(j==i+1,3.,1.)[:,None]
    b[np.arange(len(i)),i] = unit
    b[np.arange(len(i)),j] = -unit
    b = b[use].reshape(use.sum(),-1)
    eigen,vec = np.linalg.eigh(b.T@b)
    modes = np.flatnonzero(eigen>1e-7)[:14]
    assert len(modes)==14
    a = rng.normal(size=(n,len(modes))) / np.sqrt(eigen[modes])
    wave = (a@vec[:,modes].T).reshape((n,len(p),3))
    # Smooth the displacement field and translate each solvent molecule whole.
    anchor = np.r_[np.arange(584), np.arange(584,len(x),3)]
    z = mic(x[anchor,None]-p)
    w = np.exp(-np.einsum('...i,...i->...',z,z)/(2*.285**2))
    w /= w.sum(axis=1,keepdims=True)+.012
    shift = (w@wave.transpose(1,0,2).reshape(len(p),-1)).reshape(len(w),n,3).transpose(1,0,2).copy()
    target = rng.uniform(.032,.082,n)
    scale = target/np.sqrt((norm(shift[:,ca])**2).mean(axis=1))
    shift *= scale[:,None,None]
    # Back off bond stretching by Jacobi-style distance projections.
    i,j = bonds
    base = mic(x[i]-x[j])
    length = norm(base)
    degree = np.bincount(np.r_[i,j],minlength=582)
    for _ in range(5):
        d = base+shift[:,i]-shift[:,j]
        corr = d*(.85*(1-length/norm(d)))[:,:,None]
        delta = np.zeros((n,582,3))
        np.add.at(delta.transpose(1,0,2),i,-corr.transpose(1,0,2))
        np.add.at(delta.transpose(1,0,2),j, corr.transpose(1,0,2))
        shift[:,:582] += delta/degree[None,:,None]
    shift *= np.minimum(1.,CAP/norm(shift).max(axis=1))[:,None,None]
    return shift


def clash(x,shift,heavy,cap=CAP):
    # All pairs of heavy atoms, water O and ions that could get within 0.24 nm.
    # Include a soft penalty only for NEW compressions, not existing close pairs.
    h = np.r_[heavy,np.arange(582,shift.shape[1])]
    anchors = np.r_[np.arange(584),np.arange(584,len(x),3)]
    p = x[anchors[h]]
    score = np.zeros(len(shift))
    count = np.zeros(len(shift),int)
    for start in range(0,len(p),128):
        stop = min(len(p),start+128)
        d2 = np.zeros((stop-start,len(p)-start))
        for a,L in enumerate(BOX):
            dx = p[start:stop,None,a]-p[None,start:,a]
            dx -= L*np.rint(dx/L)
            d2 += dx*dx
        i,j = np.nonzero((d2 < (.24+2*cap)**2)&(d2>.18**2))
        pick = i<j
        i,j = i[pick]+start,j[pick]+start
        old = mic(p[i]-p[j])
        ref = np.minimum(.24,norm(old))
        for part in range(0,len(i),2048):
            s = slice(part,part+2048)
            d = norm(old[s]+shift[:,h[i[s]]]-shift[:,h[j[s]]])
            drop = np.maximum(0.,ref[s]-d)
            count += (drop>.015).sum(axis=1)
            score += np.square(drop/.015).sum(axis=1)
    return score,count


def propose(x0,ca,n,k,seed):
    """Return k full nm coordinate arrays, cluster fractions, JSON-safe diagnostics."""
    start = time.perf_counter()
    x = np.asarray(x0,dtype=np.float64)
    ca = np.asarray(ca,dtype=int)
    heavy,expected,bonds = topology()
    if x.shape!=(8867,3) or not np.isfinite(x).all() or not np.array_equal(ca,expected):
        raise ValueError('Expected Villin 8867 input in logical atom order')
    if not 0<k<=n:
        raise ValueError('Expected 0 < k <= n')
    shift = generate(x,ca,bonds,n,seed)
    select = time.perf_counter()
    score,count = clash(x,shift,heavy)
    i,j = np.triu_indices(len(ca),4)
    d0 = mic(x[ca[i]]-x[ca[j]])
    d = norm(d0+shift[:,ca[i]]-shift[:,ca[j]])
    soft = 1/(1+np.exp((d-.8)/.035))
    binary = (d<.8).astype(float)
    features = np.concatenate([soft,.35*binary],axis=1)
    dist = norm(features[:,None,:]-features[None,:,:])
    penalty = .12*score/(np.median(score)+1e-8)
    cost = dist+penalty[None,:]
    chosen = []
    best = np.full(n,np.inf)
    for _ in range(k):
        loss = np.minimum(best[:,None],cost).mean(axis=0)
        loss[chosen] = np.inf
        winner = int(loss.argmin())
        chosen.append(winner)
        best = np.minimum(best,cost[:,winner])
    groups = dist[:,chosen].argmin(axis=1)
    groups[chosen] = np.arange(k)
    weights = np.bincount(groups,minlength=k).astype(float)/n
    xyz = np.broadcast_to(x,(k,*x.shape)).copy()
    xyz[:,:584] += shift[chosen,:584]
    xyz[:,584:] += np.repeat(shift[chosen,584:],3,axis=1)
    amp = norm(shift[:,ca])
    a,b = bonds
    stretch = abs(norm(mic(xyz[:,a]-xyz[:,b]))-norm(mic(x[a]-x[b])))
    items = [dict(id=u, weight=float(w),ca_rms_nm=float(np.sqrt(np.mean(amp[u]**2))),
                  ca_max_nm=float(amp[u].max()),max_bond_change_nm=float(stretch[r].max()),
                  contact_flips=int(np.count_nonzero(binary[u]!=(norm(d0)<.8))),
                  clash_count=int(count[u]),clash_score=float(score[u]))
             for r,(u,w) in enumerate(zip(chosen,weights))]
    metadata = dict(n=int(n),k=int(k),seed=int(seed),selected_ids=chosen,selected=items,
                    generation_s=select-start,selection_s=time.perf_counter()-select,
                    max_shift_nm=float(norm(shift).max()),mean_contact_distance=float(dist[:,chosen].min(1).mean()),
                    proposal_weights='nearest-representative mass, not equilibrium')
    return xyz,weights,metadata
