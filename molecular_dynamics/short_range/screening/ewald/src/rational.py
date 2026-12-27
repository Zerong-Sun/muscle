import numpy as np
def fit(m,n,force):
    from fit import fn
    r=np.linspace(.0001,1.,8192);x=r*r
    y=fn(r,force)-1
    h=r**3 if force else r
    B=np.polynomial.polynomial.polyvander(x,max(m,n))
    M=np.c_[h[:,None]*B[:,:m+1],-y[:,None]*B[:,1:n+1]]
    q=np.ones_like(y)
    for i in range(8):
        z=np.linalg.lstsq(M/q[:,None],y/q,rcond=None)[0]
        den=np.r_[1,z[m+1:]];num=z[:m+1]
        q=B[:,:n+1]@den
    return num,den
def emit(label,w):
    from fit import lit
    code=[]
    for force in (True,False):
        name=('scale_' if force else 'potential_')+label
        code.append(f'static inline float32x4_t {name}(float32x4_t r,float32x4_t d) {{')
        p,q=fit(5,5,force)
        assert min(q)>0
        for a,cs in [('p',p),('q',q)]:
            for i,b in enumerate(cs):w.writerow([label,('S' if force else 'U')+a,0,0,1,i,float(np.float32(b))])
            code.append(f'    auto {a}=vdupq_n_f32({lit(cs[-1])});')
            for c in cs[-2::-1]:code.append(f'    {a}=vfmaq_f32(vdupq_n_f32({lit(c)}),{a},d);')
        h='vmulq_f32(r,d)' if force else 'r'
        code+=['    return vfmaq_f32(vdupq_n_f32(1.f),'+h+',vdivq_f32(p,q));','}']
    return '\n'.join(code)+'\n'
