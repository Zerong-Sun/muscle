"""Match CA fluctuations and contact states of the proposal pool before MD."""
import numpy as np

def exchange(z,r,bad,worst,initial,penalty=.35,hard=False):
    valid=worst<=.05
    k=len(initial)
    if valid.sum()<k:
        valid[np.argsort(worst)[:k]]=True
    # Target moments computed only on sterically screened proposals.
    d=z-z[valid].mean(0)
    d2=(d*d).sum(2)
    sig=np.sqrt(d2[valid].mean(0))
    scale=np.maximum(sig,.02)
    h=(r<.8).astype(float)
    change=np.ptp(h[valid],axis=0)>0
    h=h[:,change]
    f=h[valid].mean(0)
    soft=1/(1+np.exp(np.clip((r[:,change]-.8)/.035,-60,60)))
    smooth=soft[valid].mean(0)
    # For each seat, compare all one-for-one replacements, self included.
    def scores(others):
        mean=(d+d[others].sum(0))/k
        delta=(mean**2).sum(2)
        sigma=np.sqrt(np.maximum((d2+d2[others].sum(0))/k-delta,0))
        cost=(((sigma-sig)**2+.35*delta)/scale**2).mean(1)
        if h.shape[1]:
            p=(h+h[others].sum(0))/k
            q=(soft+soft[others].sum(0))/k
            missed=np.where(p==0,f,np.where(p==1,1-f,0.))
            if hard: missed=((p==0)|(p==1)).astype(float)
            cost+=((p-f)**2+(q-smooth)**2+penalty*missed).mean(1)
        cost+=.05*(np.log1p(bad)+np.log1p(bad[others]).sum())/k
        cost[~valid]=np.inf
        cost[others]=np.inf
        return cost
    rng=np.random.default_rng(9200)
    winner,value=None,np.inf
    for _ in range(5):
        ids=rng.choice(np.flatnonzero(valid),k,replace=False).tolist()
        if not _ and valid[initial].all(): ids=initial.copy()
        for sweep in range(8):
            old=ids.copy()
            for i in range(k):
                loss=scores(ids[:i]+ids[i+1:])
                ids[i]=int(loss.argmin())
            if old==ids: break
        if loss.min()<value:
            winner,value=ids,float(loss.min())
    return winner,np.full(k,1/k)


def cover(z,r,bad,worst,initial):
    return exchange(z,r,bad,worst,initial,penalty=6.)
