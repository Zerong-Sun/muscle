"""Generate a four-lane CPU plugin header from the ordered experiment. No installed files touched."""
import sys
from pathlib import Path
m=sys.argv[1]
assert m in ('sum','load','lj','combo','nr1','unroll','nr1only','inline','spec','mask')
s=Path('ordered.h').read_text()
def edit(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
if m=='spec':
    edit('!pme || !periodic','useSwitch || ljpme || !pme || !periodic')
    a=s.index('            if (useSwitch)')
    b=s.index('        }\n        else {\n            energy =',a)
    s=s[:a]+s[b:]
if m=='mask':
    edit('if (atomEpsilon != 0.0f) {','{')
    a=s.index('        else {\n            energy = 0.0f;')
    b=s.index('        const auto chargeProd',a)
    s=s[:a]+'''        const auto hasLJ=(FVEC(atomEpsilon)!=FVEC(0.f));
        dEdR=blendZero(dEdR,hasLJ);
        energy=blendZero(energy,hasLJ);
'''+s[b:]
if m in ('lj','combo','nr1','unroll','inline'):
    edit('!pme || !periodic','useSwitch || ljpme || !pme || !periodic')
    a=s.index('        if (atomEpsilon != 0.0f) {')
    b=s.index('            if (useSwitch)',a)
    c=s.index('        const auto chargeProd',b)
    s=s[:a]+'        {\n'+s[s.index('            const auto sig =',a):b]+'''            // A zero j-epsilon contributes +0 even when a masked lane has r=0.
            const auto hasLJ=(FVEC(atomEpsilon)!=FVEC(0.f));
            dEdR=blendZero(dEdR,hasLJ);
            energy=blendZero(energy,hasLJ);
        }
'''+s[c:]
if m in ('sum','combo','nr1','unroll','inline'):
    edit('const fvec4 newAtomForce = fvec4(atomForce) - reduceToVec3(fx, fy, fz);','''const auto xy=vpaddq_f32(fx,fy);
        const auto z0=vpaddq_f32(fz,vdupq_n_f32(0));
        const fvec4 newAtomForce=fvec4(atomForce)-fvec4(vpaddq_f32(xy,z0));''')
if m in ('load','combo','nr1','unroll','inline'):
    edit('    gatherVecPair(table.data(), index, s1, s2);','''    const ivec4 ix=index;
    const auto p=table.data();
    const auto a=vcombine_f32(vld1_f32(p+ix[0]),vld1_f32(p+ix[1]));
    const auto b=vcombine_f32(vld1_f32(p+ix[2]),vld1_f32(p+ix[3]));
    s1=vuzp1q_f32(a,b);
    s2=vuzp2q_f32(a,b);''')
if m in ('nr1','nr1only'):
    edit('const auto inverseR = rsqrt(r2);','''const auto est=vrsqrteq_f32(r2);
        const FVEC inverseR=vmulq_f32(est,vrsqrtsq_f32(vmulq_f32(est,r2),est));''')
if m=='unroll':
    edit('        for (size_t index=0;index<used;++index) {','        #pragma clang loop unroll_count(2)\n        for (size_t index=0;index<used;++index) {')
if m=='inline':
    edit('    const auto index = min(floor(x1), float(NUM_TABLE_POINTS));','    const auto index = min(FVEC(ivec4(x1)),float(NUM_TABLE_POINTS));')
Path('include/CpuNonbondedForceFvec.h').write_text(s)
