"""Fit normalized real-space factors. Emit four-lane FMA code with a fixed PME parameter guard."""
from pathlib import Path
import numpy as np,math,csv,sys
from numpy.polynomial import Chebyshev,Polynomial
beta=float(np.float32(3.12341327434))
# degree, distance warp, center, number of independent Horner chains
variants={'plain':(17,0,.5,2),'horner':(13,-.43,.34375,1),'split':(13,-.43,.34375,2),
          'quad':(13,-.43,.34375,4),'short':(11,-.46,.34375,2),'deep':(15,-.4,.375,2),'lane':(13,-.43,.34375,0),'fast':(11,-.46,.34375,0),
          'square':(11,-.37,.375,2),'dual':(11,-.37,.375,2),'compact':(9,-.37,.375,2),
          'ratio':(5,0,0,1),'tabledual':(0,0,0,0),'pack':(11,-.37,.375,2),'half':(11,-.37,.375,2),'joint':(11,-.37,.375,2),'tight':(11,-.37,.375,2)}
def fn(r,force):
    z=beta*r
    return np.array(list(map(math.erfc,z)))+force*(2/math.sqrt(math.pi))*z*np.exp(-z*z)
def coeff(d,k,c,force,sq):
    k=float(np.float32(k))
    curve=Chebyshev.interpolate(lambda u:fn(2*u/(1+np.sqrt(1+4*k*u)),force)**(.5 if sq else 1),d,domain=[0,1+k])
    return curve.convert(kind=Polynomial,domain=[c-1,c+1]).coef.astype('f')
def lit(x):return float(np.float32(x)).hex()+'f'
def kernel(label,force,co,k,c,n):
    # Divide polynomial into independent residue classes modulo n.
    name=('scale_' if force else 'potential_')+label
    line=[f'static inline float32x4_t {name}(float32x4_t r,float32x4_t d) {{',
          f'    auto t=vsubq_f32(r,vdupq_n_f32({lit(c)}));']
    if k:line.append(f'    t=vfmaq_n_f32(t,d,{lit(k)});')
    if force and label in ('pack','half','joint','tight'):
        from tuning import pack
        return '\n'.join(line+pack(co,lit,3 if label in ('pack','joint','tight') else 2, label=='tight'))+'\n'
    if n==0:
        from tuning import series
        return '\n'.join(line+series(co,n,lit))+'\n'
    var='t'
    for p in (2,4):
        if n>=p:
            line.append(f'    auto t{p}=vmulq_f32({var},{var});')
            var=f't{p}'
    for a in range(n):
        nums=co[a::n]
        line.append(f'    auto v{a}=vdupq_n_f32({lit(nums[-1])});')
        for b in nums[-2::-1]:line.append(f'    v{a}=vfmaq_f32(vdupq_n_f32({lit(b)}),v{a},{var});')
    if n==4:
        line+=['    v0=vfmaq_f32(v0,v2,t2);','    v1=vfmaq_f32(v1,v3,t2);']
    if n>=2:line.append('    v0=vfmaq_f32(v0,v1,t);')
    return '\n'.join(line+['    return v0;','}'])+'\n'
def generate():
    base=None if '--math-only' in sys.argv else Path('combo.h').read_text()
    with open('archive/coefficients.csv','w') as out:
        w=csv.writer(out,lineterminator='\n');w.writerow('variant component k center chains i coefficient'.split())
        for v,(d,k,c,n) in variants.items():
            code=''
            if v=='ratio':
                from rational import emit
                code=emit(v,w)
            for force,deg in ([] if v in ('ratio','tabledual') else [(True,d),(False,12 if v in ("joint","tight") else 16 if not k else 13)]):
                sq=v in ('joint','tight') or (force and v in ('square','dual','compact','pack','half'))
                co=coeff(deg,k,c,force,sq)
                text=kernel(v,force,co,k,c,n)
                if sq:text=text.replace('return v0;', 'return vmulq_f32(v0,v0);')
                code+=text
                for i,a in enumerate(co):w.writerow([v,'S' if force else 'U',float(np.float32(k)),c,n,i,float(a)])
            Path(v+'_math.h').write_text(code)
            if base is None:continue
            s=base.replace('enum BlockType',code+'\nenum BlockType')
            for a,b in [('useSwitch || ljpme','alphaEwald != 3.12341327434f || useSwitch || ljpme'),
                       ('approximateFunctionFromTable(ewaldScaleTable, r, FVEC(ewaldDXInv))',f'FVEC(scale_{v}(r,r2))'),
                       ('approximateFunctionFromTable(erfcTable, alphaEwald*r, FVEC(erfcDXInv))',f'FVEC(potential_{v}(r,r2))')]:
                assert s.count(a)==1
                s=s.replace(a,b)
            if v=='tabledual':s=base
            if v in ('dual','compact','ratio','tabledual','pack','half','joint','tight'):
                # No energy control flow or energy constants in the hot force-only loop.
                a=s.index('        for (size_t index=0;index<used;++index) {')
                b=s.index('    }\n    \n    if (totalEnergy)',a)
                loop=s[a:b]
                s=s[:a]+'        if (totalEnergy) {\n'+loop.replace('if (totalEnergy) {','{')+'        } else {\n'+loop.replace('if (totalEnergy) {','if constexpr(false) {')+'        }\n'+s[b:]
            Path(v+'.h').write_text(s)
if __name__=='__main__':generate()
