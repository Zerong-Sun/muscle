"""V17 gather experiments and bounded scale-port on the pinned V16 sources."""
from hashlib import sha256
from pathlib import Path

def once(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)

def between(s,a,b):
    x=s.index(a)
    return s[x:s.index(b,x)]

def src(unit):
    return Path('gen',unit+'.cpp').read_text()

def save(unit,text):
    Path('gen',unit+'.cpp').write_text(text)

s=src('Deposit')
assert sha256(s.encode()).hexdigest()=='c8a5c4c52c8b93f32a11b76c1ac8523f7f3164ac0cb6ca5f22b2cb7c3254f9b5'
s=once(s,'gridSizeX!=42 || gridSizeY!=40 || gridSizeZ!=36)', '''!(
                    (numParticles==8867 && gridSizeX==42 && gridSizeY==40 && gridSizeZ==36) ||
                    (numParticles==17734 && gridSizeX==42 && gridSizeY==40 && gridSizeZ==72) ||
                    (numParticles==2685 && gridSizeX==28 && gridSizeY==32 && gridSizeZ==27) ||
                    (numParticles==10740 && gridSizeX==28 && gridSizeY==64 && gridSizeZ==54)))''')
s=once(s,'mode<0 || mode>3 || tx<4 || ty<4 || tz<4 || tx>8 || ty>10 || tz>10','mode!=2 || tx<3 || ty<4 || tz<4 || tx>8 || ty>10 || tz>36')
s=once(s,'42%tx || 40%ty || 36%tz || halo<0 || halo>1 || block<64 || block>512','gridSizeX%tx || gridSizeY%ty || gridSizeZ%tz || halo!=0 || block<64 || block>256')
s=once(s,'const int tiles=(42/tx)*(40/ty)*(36/tz);','''const int tiles=(gridSizeX/tx)*(gridSizeY/ty)*(gridSizeZ/tz);
            int kind,wg;
            if (tiles>=32768 || !getenv("V17_VIEW") || sscanf(getenv("V17_VIEW"),"%d,%d",&kind,&wg)!=2 ||
                kind<0 || kind>9 || wg<32 || wg>256 || wg%32!=0 || getenv("V16_DUMP"))
                throw OpenMMException("Bad V17 gather mode");
            pmeDefines["VIEW17"]=cc.intToString(kind);
            pmeDefines["GROUP17"]=cc.intToString(wg);
            if (kind==1 || kind==4 || kind==7)
                pmeDefines["SECOND17"]="1";
            cerr<<"V17 "<<numParticles<<" "<<kind<<" "<<wg<<endl;''')
s=once(s,'numParticles!=8867 || force.getNumParticleParameterOffsets()', 'force.getNumParticleParameterOffsets()')
s=once(s,between(s,'                double bound=0;','                if (getenv("V14_DIRECT"))'),'''                int np=0,nn=0;
                double pos=0,neg=0;
                for (auto q:baseParticleParamVec) {
                    if (q.x>0) { np++; pos+=q.x*sqrt(ONE_4PI_EPS0); }
                    if (q.x<0) { nn++; neg-=q.x*sqrt(ONE_4PI_EPS0); }
                }
                if (np+nn!=numParticles || max(np,nn)>16384 || !(max(pos,neg)<60000))
                    throw OpenMMException("Signed PME plane overflow risk");
                double bound=pos+neg;
                cerr<<"BOUND17 "<<np<<" "<<nn<<" "<<pos<<" "<<neg<<endl;
''')
# The LJ-PME path is prohibited by the original Coulomb-only guard.
key='pmeAtomGridIndex.initialize<mm_int2>'
s=once(s,key,'''if (pmeDefines.count("SECOND17"))
                    pmeDispersionBsplineModuliZ.initialize<mm_int2>(cc,numParticles,"gatherKeys");
                '''+key)
key='pmeSpreadChargeKernel->addArg(cc.getPosq());'
s=once(s,key,'''if (pmeDefines.count("SECOND17"))
                pmeGridIndexKernel->addArg(pmeDispersionBsplineModuliZ);
            '''+key)
s=once(s,'pmeInterpolateForceKernel->addArg(pmeAtomGridIndex);','''if (pmeDefines.count("SECOND17"))
                pmeInterpolateForceKernel->addArg(pmeDispersionBsplineModuliZ);
            else
                pmeInterpolateForceKernel->addArg(pmeAtomGridIndex);''')
key='pmeInterpolateForceKernel->addArg(charges);'
s=once(s,key,key+'''
            if (pmeDefines.at("VIEW17")=="9")
                pmeInterpolateForceKernel->addArg(pmeDispersionBsplineModuliX);''')
key='pmeGridIndexKernel->execute(cc.getNumAtoms());'
s=once(s,key,key+'''
                if (pmeDefines.count("SECOND17"))
                    sort->sort(pmeDispersionBsplineModuliZ);''')
s=once(s,'pmeInterpolateForceKernel->execute(cc.getNumAtoms());','''pmeInterpolateForceKernel->execute(cc.getNumAtoms(),atoi(pmeDefines.at("GROUP17").c_str()));''')
cl=between(s,'R"v14(',')v14"')
t=once(cl,'    ) {\n    // Compute the index','''#ifdef SECOND17
        , GLOBAL int2* RESTRICT linearKeys
#endif
    ) {
    // Compute the index''')
# Only the within-tile rank needs low bits. The volume can exceed 65536.
key='int key16=(gridIndex.x*GRID_SIZE_Y+gridIndex.y)*GRID_SIZE_Z+gridIndex.z;'
t=once(t,key,'''#ifdef SECOND17
        linearKeys[atom]=make_int2(atom,(gridIndex.x*GRID_SIZE_Y+gridIndex.y)*GRID_SIZE_Z+gridIndex.z);
#endif
        int x17=gridIndex.x%TX,y17=gridIndex.y%TY,z17=gridIndex.z%TZ;
#if VIEW17 == 5
        int key16=(y17*TX+x17)*TZ+z17;
#elif VIEW17 == 6
        int key16=(z17*TX+x17)*TY+y17;
#else
        int key16=(x17*TY+y17)*TZ+z17;
#endif''')
g=between(t,'KERNEL void gridInterpolateForce','KERNEL void gridInterpolateChargeDerivatives')
a=once(g,'#ifdef DIRECT_GRID','#if VIEW17 == 2')
a=once(a,'        ) {','''#if VIEW17 == 9
        , GLOBAL const int* RESTRICT offsets
#endif
        ) {''')
key='    for (int i = GLOBAL_ID; i < NUM_ATOMS; i += GLOBAL_SIZE) {'
a=once(a,key,'''#if VIEW17 == 9
    __local float cache[VOL16];
    for (int tile=GROUP_ID; tile<NT16; tile+=NUM_GROUPS) {
        int ox=tile/(NY16*NZ16)*TX,oy=tile/NZ16%NY16*TY,oz=tile%NZ16*TZ;
        for (int k=LOCAL_ID;k<VOL16;k+=GROUP17) {
            int x=(ox+k/(LY16*LZ16))%GRID_SIZE_X;
            int y=(oy+k/LZ16%LY16)%GRID_SIZE_Y;
            int z=(oz+k%LZ16)%GRID_SIZE_Z;
            cache[k]=pmeGrid[(x*GRID_SIZE_Y+y)*GRID_SIZE_Z+z];
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        for (int i=offsets[tile]+LOCAL_ID; i<offsets[tile+1];i+=GROUP17) {
#else
'''+key+'''
#endif''')
key='        // Compute the force on this atom.'
a=once(a,key,key+'''
#if VIEW17 == 9
        int lx=gridIndex.x-ox, ly=gridIndex.y-oy, lz=gridIndex.z-oz;
        bool hit=((uint)lx<TX && (uint)ly<TY && (uint)lz<TZ);
#endif
#if VIEW17 == 7 || VIEW17 == 8
        int z[PME_ORDER];
        for (int k=0;k<PME_ORDER;k++) z[k]=(gridIndex.z+k)%GRID_SIZE_Z;
#endif''')
old=between(a,'                for (int iz =','                    force.x +=')
a=once(a,old,'''#if VIEW17 == 3 || VIEW17 == 4
                int base=ybase+gridIndex.z;
                real4 row;
                if (gridIndex.z<=GRID_SIZE_Z-4)
                    row=vload4(0,pmeGrid+base);
                else
                    row=(real4)(pmeGrid[base],pmeGrid[ybase+(gridIndex.z+1)%GRID_SIZE_Z],
                                pmeGrid[ybase+(gridIndex.z+2)%GRID_SIZE_Z],pmeGrid[ybase+(gridIndex.z+3)%GRID_SIZE_Z]);
#endif
                for (int iz=0;iz<PME_ORDER;iz++) {
#if VIEW17 == 3 || VIEW17 == 4
                    real gridvalue=(iz<4 ? row[iz] : pmeGrid[ybase+(gridIndex.z+4)%GRID_SIZE_Z]);
#elif VIEW17 == 7 || VIEW17 == 8
                    real gridvalue=pmeGrid[ybase+z[iz]];
#else
                    int zindex = gridIndex.z+iz;
                    zindex -= (zindex >= GRID_SIZE_Z ? GRID_SIZE_Z : 0);
                    int index = ybase + zindex;
#if VIEW17 == 9
                    real gridvalue=hit ? cache[((lx+ix)*LY16+ly+iy)*LZ16+lz+iz] : pmeGrid[index];
#else
                    real gridvalue=pmeGrid[index];
#endif
#endif
''')
a=once(a,'#endif\n    }\n}\n\n','''#endif
    }
#if VIEW17 == 9
        barrier(CLK_LOCAL_MEM_FENCE);
    }
#endif
}

''')
save('Gather',once(s,cl,once(t,g,a)))

s=src('OpenCLNonbondedUtilities')
assert s.count('context.getNumAtoms()!=8867')==2
save('ScaledNB',s.replace('context.getNumAtoms()!=8867','(context.getPaddedNumAtoms()>=65536 || (context.getNumAtoms()!=8867 && context.getNumAtoms()!=17734 && context.getNumAtoms()!=2685 && context.getNumAtoms()!=10740))'))
s=src('IntegrationUtilities')
s=once(s,'context.getNumAtoms()!=8867 || settleAtoms.getSize()!=2761 || !shakeAtoms.isInitialized()', '''!(
                 (context.getNumAtoms()==8867 && settleAtoms.getSize()==2761 && shakeAtoms.isInitialized()) ||
                 (context.getNumAtoms()==17734 && settleAtoms.getSize()==5522 && shakeAtoms.isInitialized()) ||
                 (context.getNumAtoms()==2685 && settleAtoms.getSize()==895 && !shakeAtoms.isInitialized()) ||
                 (context.getNumAtoms()==10740 && settleAtoms.getSize()==3580 && !shakeAtoms.isInitialized()))''')
a=between(s,'            settlePosKernel->addArg((int) shakeAtoms.getSize());','            if (getenv("MD_BOND"))')
save('ScaledInt',once(s,a,'''            if (shakeAtoms.isInitialized()) {
'''+a+'''            } else {
                // No SHAKE clusters in the two pure-water systems.
                settlePosKernel->addArg((int) 0);
                settlePosKernel->addArg(settleAtoms);
                settlePosKernel->addArg(settleParams);
            }
'''))
save('ScaledCLInt',once(src('OpenCLIntegrationUtilities'),'join ? shakeAtoms.getSize()', 'join && shakeAtoms.isInitialized() ? shakeAtoms.getSize()'))
s=once(src('ComputeContext'),'mode13 && numMolecules == 2761','mode13 && (numMolecules == 2761 || numMolecules == 5522 || numMolecules == 895 || numMolecules == 3580)')
save('ScaledContext', once(s,'if (base != 584)','if (base != (numMolecules==2761 ? 584 : numMolecules==5522 ? 1168 : 0))'))
