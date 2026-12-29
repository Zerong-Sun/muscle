"""Generate the fixed Villin OpenCL experiment from the published V14 source."""
from hashlib import sha256
from pathlib import Path

def once(s, old, new):
    assert s.count(old)==1,old
    return s.replace(old,new)

def between(s, start, end):
    a=s.index(start)
    return s[a:s.index(end,a)]

s=Path('gen/FastMesh.cpp').read_text()
assert sha256(s.encode()).hexdigest()=='6e29508b9de2dadc0b93b76ce76406d1ba7abd47743b3d9d264fd1cfde2fec77'
# Restrict this research plugin to the V14 Coulomb-only PME path. Use the
# otherwise unused dispersion array/kernel slots, keeping the OpenMM ABI.
s=once(s,'if (getenv("V14_ORDER")) {','''if (!getenv("V14_ORDER") || !getenv("V15_MODE") || PmeOrder!=5 ||
                !getenv("V14_FAST") || getenv("V14_DIRECT") || getenv("V14_SITE") ||
                getenv("V14_SPLIT") || getenv("V14_SPARSE") || !getenv("V14_PERIOD") ||
                atoi(getenv("V14_PERIOD"))!=32 || gridSizeX!=42 || gridSizeY!=40 || gridSizeZ!=36)
                throw OpenMMException("V15 requires V14 tickfive");
            const int mode=atoi(getenv("V15_MODE"));
            if (mode<1 || mode>6) throw OpenMMException("invalid V15 mode");
            pmeDefines["V15"]=cc.intToString(mode);
            cerr<<"V15 "<<mode<<endl;
            if (getenv("V14_ORDER")) {''')
key='pmeAtomGridIndex.initialize<mm_int2>'
s=once(s,key,'''pmeDispersionBsplineModuliX.initialize<mm_float4>(cc,
                        numParticles*(mode==1 ? 1 : mode==2 ? 4 : mode==4 ? 10 : 8), "sharedSplines");
                '''+key)
for k in ['pmeSpreadChargeKernel','pmeInterpolateForceKernel']:
    key=k+'->addArg(charges);'
    s=once(s,key,key+'\n            '+k+'->addArg(pmeDispersionBsplineModuliX);')
# Variant 5 uses a single producer per atom for both consumers.
key='pmeSpreadChargeKernel = program->createKernel("gridSpreadCharge");'
s=once(s,key,key+'''
            if (pmeDefines.at("V15")=="5") {
                auto& prep=pmeDispersionSpreadChargeKernel;
                prep=program->createKernel("prepareSpline");
                prep->addArg(cc.getPosq());
                for (int k=0;k<8;++k) prep->addArg();
                prep->addArg(pmeAtomGridIndex);
                prep->addArg(charges);
                prep->addArg(pmeDispersionBsplineModuliX);
            }''')
key='pmeSpreadChargeKernel->execute(cc.getNumAtoms());'
s=once(s,key,'''if (pmeDefines.at("V15")=="5") {
                auto& prep=pmeDispersionSpreadChargeKernel;
                setPeriodicBoxArgs(cc,prep,1);
                for (int k=0;k<3;++k) prep->setArg(6+k,recipBoxVectorsFloat[k]);
                prep->execute(cc.getNumAtoms());
            }
            '''+key)
cl=between(s,'R"v14(',')v14"')
a=between(cl,'KERNEL void gridSpreadCharge','KERNEL void finishSpreadCharge')
b=between(cl,'KERNEL void gridInterpolateForce','KERNEL void gridInterpolateChargeDerivatives')
geom=between(a,'        APPLY_PERIODIC_TO_POS(pos)','        if (charge == 0)')
lower=between(a,'        real3 dr =','        data[PME_ORDER-1] = scale')
last=between(a,'        data[PME_ORDER-1] = scale','        // Spread')
deriv=between(b,'        ddata[0] = -data[0];','        data[PME_ORDER-1] = scale')
pack='''        const real cell = (real)(gridIndex.x*4096+gridIndex.y*64+gridIndex.z);
'''
unpack='''        int key=(int)cache[slot].w;
        int3 gridIndex=make_int3(key>>12,(key>>6)&63,key&63);
'''
# 32 scalars per atom. Keep 15 weights, 15 derivatives, cell and charge.
values=[f'{v}[{j}].{axis}' for v in ('data','ddata') for j in range(5) for axis in 'xyz']
values.insert(3,'cell')
values.insert(7,'charge')
save=pack
restore=unpack
for j in range(8):
    save+=f'        cache[slot+{j}*NUM_ATOMS] = (real4)('+','.join(values[4*j:4*j+4])+');\n'
for j,var in enumerate(values):
    if var not in ('cell','charge'):
        restore+=f'        {var} = cache[slot+{j//4}*NUM_ATOMS].{"xyzw"[j%4]};\n'
prep='''#if V15 == 5
KERNEL void prepareSpline(GLOBAL const real4* RESTRICT posq,
        real4 periodicBoxSize, real4 invPeriodicBoxSize, real4 periodicBoxVecX, real4 periodicBoxVecY, real4 periodicBoxVecZ,
        real4 recipBoxVecX, real4 recipBoxVecY, real4 recipBoxVecZ, GLOBAL const int2* RESTRICT pmeAtomGridIndex,
        GLOBAL const real* RESTRICT charges, GLOBAL real4* RESTRICT cache) {
    const real scale = RECIP((real) (PME_ORDER-1));
    for (int slot=GLOBAL_ID; slot<NUM_ATOMS; slot+=GLOBAL_SIZE) {
        int atom=pmeAtomGridIndex[slot].x;
        real4 pos=posq[atom];
        const real charge=(CHARGE)*EPSILON_FACTOR;
        real3 data[5],ddata[5];
'''+geom+lower+deriv+last+save+'''    }
}
#endif
'''
# The same slot ordering is used across the intervening forward/inverse FFT.
a2=once(a,'        ) {','        , GLOBAL real4* RESTRICT cache) {')
b2=once(b,'        ) {','        , GLOBAL const real4* RESTRICT cache) {')
prefix=between(a2,'    for (int i = GLOBAL_ID','        int zindex =')
a2=once(a2,prefix,'''#if V15 == 6
    for (int slot=GLOBAL_ID; slot<NUM_ATOMS; slot+=GLOBAL_SIZE) {
        const int lane=0;
#else
    for (int i=GLOBAL_ID; i<NUM_ATOMS*5; i+=GLOBAL_SIZE) {
        const int slot=i/5, lane=i%5;
#endif
#if V15 == 5
        real charge=cache[slot+NUM_ATOMS].w;
        if (charge==0) continue;
        real3 ddata[5];
'''+restore+'''#else
        int atom=pmeAtomGridIndex[slot].x;
        real4 pos=posq[atom];
        const real charge=(CHARGE)*EPSILON_FACTOR;
        if (charge==0) continue;
'''+geom+lower+'''#if V15 == 2
        if (lane==0) {
'''+pack+'''            cache[slot]=(real4)(data[0],cell);
            cache[slot+NUM_ATOMS]=(real4)(data[1],dr.x);
            cache[slot+2*NUM_ATOMS]=(real4)(data[2],dr.y);
            cache[slot+3*NUM_ATOMS]=(real4)(data[3],dr.z);
        }
#elif V15 == 1
        if (lane==0) {
'''+pack+'''            cache[slot]=(real4)(dr,cell);
        }
#else
        real3 ddata[5];
'''+deriv+'''#endif
'''+last+'''#if V15 == 3 || V15 == 6
        if (lane==0) {
'''+save+'''        }
#elif V15 == 4
'''+pack+'''        for (int j=0;j<5;j++) if (j==lane) {
            cache[slot+j*NUM_ATOMS]=(real4)(data[j],cell);
            cache[slot+(j+5)*NUM_ATOMS]=(real4)(ddata[j],charge);
        }
#endif
#endif
#if V15 == 6
        for (int iz=0;iz<5;++iz) {
#else
        int iz=lane;
#endif
''')
a2=once(a2,'#ifdef ONE_SITE','#if V15 == 6')
old=between(b2,'        APPLY_PERIODIC_TO_POS(pos)','        // Compute the force')
b2=once(b2,old,'''        real q=CHARGE*EPSILON_FACTOR;
        if (q==0) continue;
        int slot=i;
#if V15 == 1 || V15 == 2
'''+unpack+'''#if V15 == 1
        real3 dr=cache[slot].xyz;
'''+lower[lower.index('        data[PME_ORDER-1]'):]+'''#else
        real3 dr=make_real3(cache[slot+NUM_ATOMS].w,cache[slot+2*NUM_ATOMS].w,cache[slot+3*NUM_ATOMS].w);
        for (int j=0;j<4;++j) data[j]=cache[slot+j*NUM_ATOMS].xyz;
        data[4]=make_real3(0);
#endif
'''+deriv+last+'''#elif V15 == 4
'''+unpack+'''        for (int j=0;j<5;++j) {
            data[j]=cache[slot+j*NUM_ATOMS].xyz;
            ddata[j]=cache[slot+(j+5)*NUM_ATOMS].xyz;
        }
#else
'''+restore+'''#endif
''')
out=once(once(cl,a,prep+a2),b,b2)
Path('gen/SharedMesh.cpp').write_text(once(s,cl,out))
