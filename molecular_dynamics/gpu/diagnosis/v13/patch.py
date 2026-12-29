"""Specialize V13 in a scratch build of the V12 sources. Fixed Villin topology only."""
import json
from pathlib import Path
import sys

SRC = Path(__file__).resolve().parents[2]/'src'
sys.path.insert(1, str(SRC))
import finite

BASE = 3.12341327434
ALPHAS = (3.5, 3.2/.9)
# Half the coarse margin must cover both the shift limit and radius.
BOUNDS = {
    'normal': (.004, .060, .019, .034, .20),
    'mid': (.005, .082, .028, .037, .24),
    'long': (.006, .105, .036, .044, .30),
    'extra': (.007, .130, .045, .049, .36),
}


def edit(src, old, new, count=1):
    if src.count(old) != count:
        raise ValueError(old)
    return src.replace(old, new)


def coulomb(alpha):
    # The functions of alpha*r are identical. Absorb the change of variable
    # into coefficients at build time. Verify the extended domain on frames.
    c = json.loads((SRC/'fp7.json').read_text())
    t = alpha/BASE
    c[0] *= t
    c[1] *= t*t
    for first, last in [(4,12),(12,23)]:
        for i in range(first,last):
            c[i] *= t**(i-first)
    pair = edit(Path('gen/fp7.cl').read_text(), finite.formula(), finite.formula(c))
    return pair.replace('const real prefactor = ONE_4PI_EPS0*CHARGE1*CHARGE2*invR;',
                'const real prefactor = (r2 < 0.81f ? ONE_4PI_EPS0*CHARGE1*CHARGE2*invR : 0.0f);', 1)


def patch():
    ctx = Path('gen/ComputeContext.cpp')
    code = edit(ctx.read_text(), '        sort(molBins.begin(), molBins.end());',
                Path(__file__).with_name('order.cpp.inc').read_text())
    code = edit(code, 'bool useHilbert = (numMolecules > 5000',
                'bool useHilbert = ((numMolecules == 2761 && getenv("V13_ORDER") && string(getenv("V13_ORDER"))=="hilbert") || numMolecules > 5000')
    code = edit(code, '0.2*getNonbondedUtilities()', '(numMolecules==2761 && getenv("V13_ORDER") && string(getenv("V13_ORDER"))=="bin" ? 0.65 : 0.2)*getNonbondedUtilities()')
    ctx.write_text(code)
    p = Path('gen/CommonCalcNonbondedForce.cpp')
    s = p.read_text()
    marker = '    if (getenv("EW") && string(getenv("EW"))=="fp7") {'
    code = ''
    for index, alpha in enumerate(ALPHAS):
        code += f'''    if (getenv("EW") && string(getenv("EW"))=="q90_{index}") {{
        if (nonbondedMethod!=PME || fabs(alpha-{alpha})>1e-8 ||
            force.getCutoffDistance()!=1.0 || force.getNumParticles()!=8867 ||
            cc.getUseMixedPrecision() || cc.getUseDoublePrecision())
            throw OpenMMException("V13 requires fixed single-precision Villin PME");
        int tagged = 0;
        for (int k=0; k<8867; ++k) {{
            double q, sig, eps;
            force.getParticleParameters(k, q, sig, eps);
            if ((float)q == 0.417f) {{
                if (eps != 0.0) throw OpenMMException("Nonzero LJ on V13 water tag");
                ++tagged;
            }}
        }}
        if (tagged != 5522 || force.getNumParticleParameterOffsets()!=0)
            throw OpenMMException("V13 requires unmodified TIP3P charges");
        pairCode=R"mmcode({coulomb(alpha)})mmcode";
    }}
'''
    p.write_text(edit(s, marker, code+marker))
    p = Path('gen/OpenCLNonbondedUtilities.cpp')
    s = p.read_text()
    a = s.index('if (getenv("MOTION")) defines["MOTION"]')
    b = s.index(')mmcode";', a)
    x = s[a:b]
    options, padding = '', ''
    for key, (dt,h,m,shift,pad) in BOUNDS.items():
        assert max(m,h)+shift < pad/2
        cond = f'getenv("V13_BOUNDS") && string(getenv("V13_BOUNDS"))=="{key}"'
        padding += f'\n    if ({cond}) padding = {pad};'
        options += f'''if ({cond}) {{
            defines["Q_SHIFT"]="{dt}f";
            defines["Q_H"]="{h}f";
            defines["Q_M"]="{m}f";
            defines["Q_CAP"]="{shift}f";
        }}
        '''
    options += '''if (getenv("V13_TAG")) {
            if (!getenv("EW") || (string(getenv("EW"))!="q90_0" && string(getenv("EW"))!="q90_1") ||
                !getenv("MOTION") || !getenv("LOCAL_RANK") || getenv("TIER") || getenv("HALVES"))
                throw OpenMMException("Invalid V13 dual list");
            defines["Q_TAG"]="1";
        }
        '''
    sphere = x[x.index('    real3 shift ='):x.index('\n}', x.index('inline real4 sphere'))]
    x = edit(x, sphere, '''#ifdef Q_SHIFT
    real3 shift = Q_SHIFT*v.xyz;
    real radius = v.w > 0.5f ? Q_H : Q_M;
    if (dot(shift,shift) > Q_CAP*Q_CAP || dot(shift,shift) > radius*radius) shift = (real3)(0);
#ifdef Q_TAG
    // Sign carries the zero-LJ flag. The live validity test squares w.
    if (p.w == 0.417f) radius = -radius;
#endif
    return (real4)(p.xyz+shift, radius);
#else
'''+sphere+'''
#endif''')
    limit = 'real limit = 1.00002f+pos2.w+posBuffer[warpStart+j].w;'
    x = edit(x, limit, '''
#ifdef Q_TAG
                                real a = pos2.w, b = posBuffer[warpStart+j].w;
                                real limit = (min(a,b)<0 ? 0.90002f : 1.00002f)+fabs(a)+fabs(b);
#else
                                '''+limit+'''
#endif''', 4)
    s = s[:a]+options+x+s[b:]
    key = 'if (getenv("MOTION")) padding = 0.20;'
    p.write_text(edit(s, key, key+padding))
    check = (SRC/'check_list.inc').read_text()
    check = edit(check, 'if(d2>=1.0)continue;', '''if(d2>=1.0)continue;
            // Use topology IDs rather than charge tags as the independent oracle.
            auto waterH = [&](int row) {
                int logical = context.getAtomIndex()[row];
                return logical>=584 && (logical-584)%3!=0;
            };
            if(getenv("V13_TAG") && d2>=0.81 && (waterH(i)||waterH(j)))continue;''')
    p = Path('list/checked.cpp')
    p.parent.mkdir(exist_ok=True)
    key = 'downloadCountEvent.wait();'
    p.write_text(edit(s,key,key+'\n'+check))


if __name__ == '__main__':
    patch()
