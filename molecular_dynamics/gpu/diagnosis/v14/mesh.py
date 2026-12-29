"""Build opt-in OpenCL PME variants from the pinned V13 scratch tree."""
from pathlib import Path


def once(s,a,b):
    if s.count(a)!=1:
        raise ValueError(a)
    return s.replace(a,b)


def kernel(s):
    s=once(s,'int atom = pmeAtomGridIndex[i/PME_ORDER].x;', '''#ifdef DIRECT_GRID
        int atom = i/PME_ORDER;
#else
        int atom = pmeAtomGridIndex[i/PME_ORDER].x;
#endif''')
    s=once(s,'int atom = pmeAtomGridIndex[i].x;', '''#ifdef DIRECT_GRID
        int atom = i;
#else
        int atom = pmeAtomGridIndex[i].x;
#endif''')
    # Each atom deposits at most one value per grid point. Accumulate
    # Euclidean remainders in uint and signed quotients in int, carry once.
    s=once(s,'ATOMIC_ADD(&pmeGrid[index], (mm_ulong) realToFixedPoint(add));','''#ifdef SPLIT_GRID
                    mm_long v = realToFixedPoint(add);
                    GLOBAL uint* words = (GLOBAL uint*) pmeGrid;
                    atomic_add(words+index, (uint)v & 262143u);
                    atomic_add(words+index+GRID_SIZE_X*GRID_SIZE_Y*GRID_SIZE_Z, (uint)(v >> 18));
#else
                    ATOMIC_ADD(&pmeGrid[index], (mm_ulong) realToFixedPoint(add));
#endif''')
    s=once(s,'grid2[index] = scale*grid1[index];','''#ifdef SPLIT_GRID
        GLOBAL const uint* words = (GLOBAL const uint*)grid1;
        mm_long v = (mm_long)as_int(words[index+gridSize])*262144L+(mm_long)words[index];
        grid2[index] = scale*v;
#else
        grid2[index] = scale*grid1[index];
#endif''')
    # Alternative decomposition: one thread owns an entire z stencil.
    s=once(s,'i < NUM_ATOMS*PME_ORDER; i += GLOBAL_SIZE) {','''i < NUM_ATOMS*PME_ORDER; i += GLOBAL_SIZE) {
#ifdef ONE_SITE
        if (i >= NUM_ATOMS) break;
        int atom = i;
#else''')
    s=once(s,'int atom = pmeAtomGridIndex[i/PME_ORDER].x;\n#endif','int atom = pmeAtomGridIndex[i/PME_ORDER].x;\n#endif\n#endif')
    s=once(s,'int iz = i%PME_ORDER;', '''#ifdef ONE_SITE
        for (int iz=0; iz<PME_ORDER; ++iz) {
#else
        int iz = i%PME_ORDER;
#endif''')
    s=once(s,'\n    }\n}\n\n#ifdef USE_FIXED_POINT_CHARGE_SPREADING\n\nKERNEL void finishSpreadCharge','''
#ifdef ONE_SITE
        }
#endif
    }
}

#ifdef USE_FIXED_POINT_CHARGE_SPREADING

KERNEL void finishSpreadCharge''')
    return s


def patch():
    p=Path('gen/CommonCalcNonbondedForce.cpp')
    pristine=Path('v13.cpp')
    if not pristine.exists():
        pristine.write_bytes(p.read_bytes())
    s=pristine.read_text()
    cl=kernel(Path('omm/platforms/common/src/kernels/pme.cc').read_text())
    s=once(s,'            pmeDefines["PME_ORDER"] = cc.intToString(PmeOrder);','''            const int PmeOrder = getenv("V14_ORDER") ? atoi(getenv("V14_ORDER")) : 5;
            if (getenv("V14_ORDER")) {
                if (PmeOrder<4 || PmeOrder>6 || !useFixedPointChargeSpreading || useCpuPme ||
                    deviceIsCpu || doLJPME || cc.getUseDoublePrecision() || cc.getUseMixedPrecision() ||
                    numParticles!=8867 || force.getNumParticleParameterOffsets()!=0 || getenv("MD_MESH") ||
                    gridSizeX<8 || gridSizeY<8 || gridSizeZ<8)
                    throw OpenMMException("V14 needs the fixed Villin single precision PME system");
                double bound=0;
                for (int i=0; i<numParticles; i++) bound+=fabs(baseParticleParamVec[i].x)*sqrt(ONE_4PI_EPS0);
                if (!(bound<100000)) throw OpenMMException("V14 charge bound exceeded");
                if (getenv("V14_DIRECT")) pmeDefines["DIRECT_GRID"]="1";
                if (getenv("V14_SPLIT")) pmeDefines["SPLIT_GRID"]="1";
                if (getenv("V14_SITE")) pmeDefines["ONE_SITE"]="1";
                cerr<<"V14 "<<PmeOrder<<" "<<gridSizeX<<" "<<gridSizeY<<" "<<gridSizeZ<<" "<<bound<<" "
                    <<pmeDefines.count("DIRECT_GRID")<<pmeDefines.count("SPLIT_GRID")<<pmeDefines.count("ONE_SITE")<<endl;
            }
            pmeDefines["PME_ORDER"] = cc.intToString(PmeOrder);''')
    s=once(s,': CommonKernelSources::pme, replacements), pmeDefines);',
           ': (getenv("V14_ORDER") ? string(R"v14('+cl+')v14") : CommonKernelSources::pme), replacements), pmeDefines);')
    s=once(s,'if (stepsToSort <= 0 || doLJPME) {','if (!pmeDefines.count("DIRECT_GRID") && (stepsToSort <= 0 || doLJPME)) {')
    p.write_text('#include <iostream>'+chr(10)+s)


if __name__=='__main__':
    patch()
