"""Continuous force-potential mismatch for FP32 coefficients, evaluated in FP64 away from knots."""
import numpy as np,math
from numpy.polynomial import Polynomial as P
from fit import beta,variants
def evaluate(rows):
    r=(np.arange(131072)+.5)/131072
    def coeff(v,component):
        a=[x for x in rows if x['variant']==v and x['component']==component]
        assert [int(x['i']) for x in a]==list(range(len(a)))
        return P([float(x['coefficient']) for x in a])
    def rational(component):
        a,b=coeff('ratio',component+'p'),coeff('ratio',component+'q')
        x=r*r
        assert min(b.coef)>0
        v=a(x)/b(x)
        dv=2*r*(a.deriv()(x)-v*b.deriv()(x))/b(x)
        return (1+r**3*v if component=='S' else 1+r*v),v+r*dv
    z=beta*np.arange(2052)/2048
    tabU=np.array(list(map(math.erfc,z)),dtype='f').astype('d')
    tabS=(tabU+float(np.float32(2/math.sqrt(math.pi)))*z*np.exp(-z*z)).astype('f').astype('d')
    def linear(tab,fac):
        x=r*fac
        k=x.astype(int)
        df=tab[k+1]-tab[k]
        return tab[k]+(x-k)*df,fac*df
    for v in ['combo',*variants,'hybrid']:
        if v in ('combo','tabledual'):
            S,_=linear(tabS,2048.)
            U,dU=linear(tabU,beta*float(np.float32(2048/beta)))
        elif v=='ratio':
            S,_=rational('S');U,dU=rational('U')
        else:
            m='joint' if v=='hybrid' else v
            _,k,c,_=variants[m]
            k=float(np.float32(k))
            t=r+k*r*r-c
            a,b=coeff(m,'S'),coeff(m,'U')
            S=a(t)
            if v in ('square','dual','compact','pack','half','joint','tight'):S=S*S
            U=b(t)
            dU=(1+2*k*r)*b.deriv()(t)
            if v=='hybrid':S,_=rational('S')
            if m in ('joint','tight'):dU=2*U*dU;U=U*U
        err=S-U+r*dU
        yield [v,len(r),np.sqrt(np.mean(err**2)),np.max(np.abs(err)),np.sqrt(np.mean(err[r>.99]**2)),np.min(S),np.min(U)]
