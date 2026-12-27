"""Generate power series using FMLA-by-lane to avoid broadcasting every coefficient."""
def series(co,n,lit):
    m=len(co)
    vals=[lit(q) for q in co]+['0.f']*((-m)%4)
    out=[]
    for i in range(0,m,4):
        j=i//4
        out+=['    float32x4_t z%d={%s};'%(j,','.join(vals[i:i+4])),f'    asm("" : "+w"(z{j}));']
    out+=['    auto a=vdupq_laneq_f32(z0,0);','    auto b=vdupq_laneq_f32(z0,1);','    auto u2=vmulq_f32(t,t);']
    for i in range(2,m,2):
        if i>2:
            j=(i//4)*2
            out.append(f'    auto u{i}=vmulq_f32(u{j},u{i-j});')
        out.append(f'    a=vfmaq_laneq_f32(a,u{i},z{i//4},{i%4});')
        if i+1<m:out.append(f'    b=vfmaq_laneq_f32(b,u{i},z{i//4},{i%4+1});')
    return out+['    return vfmaq_f32(a,b,t);','}']

def pack(co,lit,limit,keep):
    # Keep the exact even/odd Horner operation order. Hide only the packed constants
    # from loop-invariant broadcast hoisting, using an empty register constraint.
    assert len(co)==12
    code=['    auto u=vmulq_f32(t,t);']
    for j in range(limit):
        code+=['    float32x4_t z%d={%s};'%(j,','.join(lit(c) for c in co[4*j:4*j+4])),f'    asm("" : "+w"(z{j}));']
    if keep:code=[s.replace('asm(', 'asm volatile(') for s in code]
    def val(i):
        return f'vdupq_laneq_f32(z{i//4},{i%4})' if i<4*limit else f'vdupq_n_f32({lit(co[i])})'
    for a,name in [(0,'a'),(1,'b')]:
        code+=[f'    auto {name}={val(10+a)};']
        for i in range(8+a,-1,-2):code.append(f'    {name}=vfmaq_f32({val(i)},{name},u);')
    return code+['    auto v0=vfmaq_f32(a,b,t);','    return v0;','}']
