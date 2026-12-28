"""Exploratory fits for S only, preceding the constrained joint fit.

Retain the unsuccessful shapes. The rough 256-point screen ignores device
rounding, the error of U and the residual of its derivative.
"""
import csv

import numpy as np
from numpy.polynomial.polynomial import polyvander, polyval
from fit_joint import targets


def scout():
    r,_,s=targets(2048)
    r,s=r[::8],s[::8]
    with open('scout.csv','x') as out:
        w=csv.writer(out)
        w.writerow('shape degree a b rms_S'.split())
        for kind in ('gaussian','exp','cube','expZ','power'):
            for degree in range(4 if kind=='exp' else 7,11):
                def score(a,b):
                    z=r-.25
                    g=1
                    power=1
                    if kind=='exp':
                        g=np.exp(-b*r*r-a*r)
                    elif kind=='gaussian':
                        g=np.exp(-b*r*r)
                    elif kind=='expZ':
                        g=np.exp(-b*r*r)
                        z=r+a*r*r-.25
                    elif kind=='cube':
                        z=r+r*r*(b*r+a)-.3
                        if min(1+2*a*r+3*b*r*r)<.001:
                            return 1
                        power=2
                    else:
                        z=r+a*r*r-.3
                        power=b
                    q=(s/g)**(1/power)
                    A=polyvander(z,degree)*(s/q)[:,None]
                    c=np.linalg.lstsq(A,s,rcond=None)[0]
                    return np.sqrt(np.mean((g*polyval(z,c)**power-s)**2))
                lo,hi={'exp':(-5.,6.),'cube':(-1.,.25),'gaussian':(0.,0.)}.get(kind,(-.49,.15))
                x0,x1=(-.5,.8) if kind=='cube' else (.5,16.)
                dx=(hi-lo)/25
                dy=(x1-x0)/25
                initial_b=range(1,9) if kind=='power' else np.linspace(x0,x1,26)
                vals=sorted((score(a,b),a,b) for a in np.unique(np.linspace(lo,hi,26)) for b in initial_b)
                for j in range(12):
                    dx*=.52
                    dy*=.52
                    grid={(a,b) for _,x,y in vals[:6] for a in [x-dx,x,x+dx]
                          for b in ([y] if kind=='power' else [y-dy,y,y+dy])}
                    vals=sorted((score(a,b),a,b) for a,b in grid)
                rms,a,b=vals[0]
                w.writerow([kind,degree,a,b,rms])


if __name__=='__main__':
    scout()
