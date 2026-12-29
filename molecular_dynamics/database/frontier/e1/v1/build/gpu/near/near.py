"""Specialize V17 GPU direct-space sources to the fixed Villin BCC model.

patch(common, nb, model) takes Gather.cpp and ScaledNB.cpp text and a fitted
mesh.model.Model. The caller MUST also replace the reciprocal term and the
self energy. The short-distance and exclusion terms share one polynomial.
"""
import numpy as np
from numpy.polynomial import Polynomial


def literal(value):
    return float(np.float32(value)).hex() + 'f'


def horner(coeff):
    expr = literal(coeff[-1])
    for c in reversed(coeff[:-1]):
        expr = f'fma({expr},bccT,{literal(c)})'
    return expr


def kernels(model):
    # A(t) = near-kernel regularizer; center at t=1/2 for float evaluation.
    # The regular energy is -2 A/R; the radial force divided by r is 4 A'/R^3.
    R = float(model.rc)
    assert .50 <= R <= 1. and len(model.a) == 8
    a = Polynomial(model.a)
    assert abs(a(1)-.5)<1e-8 and abs(a.deriv()(1)+.25)<1e-8
    b = a(Polynomial([.5, 1.]))
    v = horner(-2/R*b.coef)
    f = horner(4/R**3*b.deriv().coef)
    t = f'fma(r2,{literal(1/R**2)},-0.5f)'
    limit = literal(R*R)
    # V17 convention: dEdR holds -dU/dr / r. No switch or LJPME on this system.
    pair = f"""{{
    const unsigned int includeInteraction = (!isExcluded && r2 < CUTOFF_SQUARED);
    const real bccT = {t};
    const real bccQ = r2 < {limit} ? ONE_4PI_EPS0*CHARGE1*CHARGE2 : 0.0f;
    const real bccSig = (SIGMA_EPSILON1.x + SIGMA_EPSILON2.x)*invR;
    const real bccSig2 = bccSig*bccSig;
    const real bccSig6 = bccSig2*bccSig2*bccSig2;
    const real bccEps6 = bccSig6*(SIGMA_EPSILON1.y*SIGMA_EPSILON2.y);
    const real bccInv2 = invR*invR;
    const real bccForce = fma(invR,bccInv2,{f});
    const real bccLJ = bccEps6*(12.0f*bccSig6-6.0f);
    dEdR += includeInteraction ? fma(bccQ,bccForce,bccLJ*bccInv2) : 0.0f;
#ifdef INCLUDE_ENERGY
    tempEnergy += includeInteraction ? fma(bccQ,invR+{v},bccEps6*(bccSig6-1.0f)) : 0.0f;
#endif
}}
"""
    # The long-range exclusion is near minus bare, so no singular subtraction
    # is needed in the inner branch (including r=0). 1-4 terms stay in OpenMM.
    exclusion = f"""const float4 exclusionParams = PARAMS[index];
real3 delta = make_real3(pos2.x-pos1.x, pos2.y-pos1.y, pos2.z-pos1.z);
#if USE_PERIODIC
    APPLY_PERIODIC_TO_DELTA(delta)
#endif
const real r2 = delta.x*delta.x + delta.y*delta.y + delta.z*delta.z;
if (r2 < {limit}) {{
    const real bccT = {t};
    delta *= exclusionParams.x*{f};
    energy += exclusionParams.x*{v};
}} else {{
    const real invR = RSQRT(r2);
    delta *= -exclusionParams.x*invR*invR*invR;
    energy -= exclusionParams.x*invR;
}}
real3 force1 = -delta;
real3 force2 = delta;
"""
    return pair, exclusion


def patch(common, nb, model):
    pair, exclusion = kernels(model)
    marker = '    string source = cc.replaceStrings(pairCode, defines);'
    orig = 'CommonKernelSources::pmeExclusions'
    assert common.count(marker)==1 and common.count(orig)==1
    common = common.replace(orig, 'R"bcc('+exclusion+')bcc"')
    common = common.replace(marker, '''    if (nonbondedMethod!=PME || !hasCoulomb || !hasLJ || hasOffsets ||
            !usePosqCharges || !force.getIncludeDirectSpace() || force.getUseSwitchingFunction() ||
            force.getCutoffDistance()!=1.0 || cc.getUseDoublePrecision() || cc.getUseMixedPrecision() ||
            numParticles!=8867 || force.getNumExceptions()!=11469 || pmeio!=NULL)
        throw OpenMMException("BCC direct term requires the fixed single-precision Villin model");
    int bccTags = 0;
    for (int i=0; i<numParticles; ++i) {
        double q, sig, eps;
        force.getParticleParameters(i, q, sig, eps);
        const bool tag = (float)q==0.417f || (float)q==0.4275f || (float)q==0.4102f;
        if (tag != (eps==0.0))
            throw OpenMMException("BCC zero-LJ tag mismatch");
        bccTags += tag;
    }
    if (bccTags!=5525)
        throw OpenMMException("BCC zero-LJ count mismatch");
    pairCode=R"bcc('''+pair+''')bcc";
'''+marker)
    # V13's sign bit is squared away for the live displacement test. The broad
    # phase still uses the 1.0 nm LJ cutoff. Narrow only zero-LJ endpoint pairs.
    marker = 'if (getenv("V13_TAG")) {'
    assert nb.count(marker)==1
    nb = nb.replace(marker, '''if (!getenv("BCC_FULL_LIST") && getenv("MOTION") &&
                    getenv("V13_BOUNDS") && !getenv("HALVES") && !getenv("TIER"))
                defines["Q_TAG"]="1";
        '''+marker)
    tag = 'if (p.w == 0.417f) radius = -radius;'
    assert nb.count(tag)==1 and nb.count('0.90002f : 1.00002f')==4
    nb = nb.replace(tag, 'if (p.w == 0.417f || p.w == 0.4275f || p.w == 0.4102f) radius = -radius;')
    nb = nb.replace('0.90002f : 1.00002f', literal(float(model.rc)+.00002)+' : 1.00002f')
    return common, nb
