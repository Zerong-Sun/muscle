"""Generate exact PME local-deposit kernels for the pinned V14 Villin plugin."""
from hashlib import sha256
from pathlib import Path

def once(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)

def between(s,start,end):
    a=s.index(start)
    return s[a:s.index(end,a)]

s=Path('gen/FastMesh.cpp').read_text()
assert sha256(s.encode()).hexdigest()=='6e29508b9de2dadc0b93b76ce76406d1ba7abd47743b3d9d264fd1cfde2fec77'
# Keep the existing OpenMM ABI. The unused LJ-PME array and kernel slots are
# reserved for bounds and instrumentation only in this Coulomb-only plugin.
s='#include <fstream>\n'+s
s=once(s,'if (getenv("V14_ORDER")) {','''if (!getenv("V14_ORDER") || !getenv("V16_LAYOUT") || PmeOrder!=5 ||
                !getenv("V14_FAST") || getenv("V14_DIRECT") || getenv("V14_SITE") ||
                getenv("V14_SPLIT") || getenv("V14_SPARSE") || !getenv("V14_PERIOD") ||
                atoi(getenv("V14_PERIOD"))!=32 || gridSizeX!=42 || gridSizeY!=40 || gridSizeZ!=36)
                throw OpenMMException("V16 requires V14 tickfive");
            int mode,tx,ty,tz,halo,block;
            if (sscanf(getenv("V16_LAYOUT"),"%d,%d,%d,%d,%d,%d",&mode,&tx,&ty,&tz,&halo,&block)!=6 ||
                mode<0 || mode>3 || tx<4 || ty<4 || tz<4 || tx>8 || ty>10 || tz>10 ||
                42%tx || 40%ty || 36%tz || halo<0 || halo>1 || block<64 || block>512 || block%32 ||
                (tx+4+2*halo)*(ty+4+2*halo)*(tz+4+2*halo)>4000)
                throw OpenMMException("invalid V16 layout");
            const int tiles=(42/tx)*(40/ty)*(36/tz);
            pmeDefines["V16_MODE"]=cc.intToString(mode);
            pmeDefines["TX"]=cc.intToString(tx);
            pmeDefines["TY"]=cc.intToString(ty);
            pmeDefines["TZ"]=cc.intToString(tz);
            pmeDefines["HALO16"]=cc.intToString(halo);
            pmeDefines["WG16"]=cc.intToString(block);
            if (getenv("V16_DUMP")) pmeDefines["COUNT16"]="1";
            cerr<<"V16 "<<getenv("V16_LAYOUT")<<" "<<pmeDefines.count("COUNT16")<<endl;
            if (getenv("V14_ORDER")) {''')
key='pmeAtomGridIndex.initialize<mm_int2>'
s=once(s,key,'''pmeDispersionBsplineModuliX.initialize<int>(cc,tiles+1,"tileOffsets");
                if (pmeDefines.count("COUNT16"))
                    pmeDispersionBsplineModuliY.initialize<mm_int4>(cc,cc.getNumThreadBlocks()*block,"depositCounts");
                '''+key)
key='pmeSpreadChargeKernel = program->createKernel("gridSpreadCharge");'
s=once(s,key,key+'''
            if (atoi(pmeDefines.at("V16_MODE").c_str())>=2) {
                pmeDispersionGridIndexKernel=program->createKernel("locateTiles");
                pmeDispersionGridIndexKernel->addArg(pmeAtomGridIndex);
                pmeDispersionGridIndexKernel->addArg(pmeDispersionBsplineModuliX);
            }''')
key='pmeSpreadChargeKernel->addArg(charges);'
s=once(s,key,key+'''
            pmeSpreadChargeKernel->addArg(pmeDispersionBsplineModuliX);
            if (pmeDefines.count("COUNT16"))
                pmeSpreadChargeKernel->addArg(pmeDispersionBsplineModuliY);''')
key='sort->sort(pmeAtomGridIndex);'
s=s.replace(key,key+'''
                if (atoi(pmeDefines.at("V16_MODE").c_str())>=2)
                    pmeDispersionGridIndexKernel->execute(pmeDispersionBsplineModuliX.getSize());''',1)
key='pmeSpreadChargeKernel->execute(cc.getNumAtoms());'
s=once(s,key,'''int wg16=atoi(pmeDefines.at("WG16").c_str());
            pmeSpreadChargeKernel->execute(cc.getNumThreadBlocks()*wg16,wg16);
            if (pmeDefines.count("COUNT16")) {
                vector<mm_int2> grid;
                vector<mm_int4> counts;
                pmeGrid2.download(grid);
                pmeDispersionBsplineModuliY.download(counts);
                mm_int4 sum(0,0,0,0);
                for (auto v : counts) {
                    sum.x+=v.x; sum.y+=v.y; sum.z+=v.z; sum.w+=v.w;
                }
                ofstream dump(getenv("V16_DUMP"), ios::binary | ios::app);
                dump.write((char*)&sum,sizeof(sum));
                dump.write((char*)grid.data(),sizeof(mm_int2)*grid.size());
                if (!dump) throw OpenMMException("V16 dump failed");
            }''')
cl=between(s,'R"v14(',')v14"')
kernel=between(cl,'KERNEL void gridSpreadCharge','KERNEL void finishSpreadCharge')
defs='''#define NX16 (GRID_SIZE_X/TX)
#define NY16 (GRID_SIZE_Y/TY)
#define NZ16 (GRID_SIZE_Z/TZ)
#define LX16 (TX+4+2*HALO16)
#define LY16 (TY+4+2*HALO16)
#define LZ16 (TZ+4+2*HALO16)
#define VOL16 (LX16*LY16*LZ16)
#define NT16 (NX16*NY16*NZ16)
#define G16 (GRID_SIZE_X*GRID_SIZE_Y*GRID_SIZE_Z)
#ifdef COUNT16
#define HIT16(k) tally.k++
#else
#define HIT16(k)
#endif
KERNEL void locateTiles(GLOBAL const int2* RESTRICT keys, GLOBAL int* RESTRICT offsets) {
    for (int t=GLOBAL_ID; t<=NT16; t+=GLOBAL_SIZE) {
        int lo=0,hi=NUM_ATOMS;
        while (lo<hi) {
            int mid=(lo+hi)/2;
            if ((keys[mid].y>>16)<t) lo=mid+1;
            else hi=mid;
        }
        offsets[t]=lo;
    }
}

'''
t=once(cl,'R"v14(', 'R"v14('+defs)
key='pmeAtomGridIndex[atom] = make_int2(atom, gridIndex.x*GRID_SIZE_Y*GRID_SIZE_Z+gridIndex.y*GRID_SIZE_Z+gridIndex.z);'
t=once(t,key,'''int key16=(gridIndex.x*GRID_SIZE_Y+gridIndex.y)*GRID_SIZE_Z+gridIndex.z;
#if V16_MODE > 0
        key16+=(((gridIndex.x/TX)*NY16+gridIndex.y/TY)*NZ16+gridIndex.z/TZ)<<16;
#endif
        pmeAtomGridIndex[atom]=make_int2(atom,key16);''')
sig=between(kernel,'KERNEL void gridSpreadCharge','        ) {')
setup=between(kernel,'        real4 pos = posq[atom]','        int zindex =')
setup=setup[:setup.index('        // Spread')]
original=between(kernel,'        int zindex =','        for (int ix =')
normal=between(kernel,'        for (int ix =','        real add =')
rounding=between(kernel,'                    real x = add','                    atomic_add(words+index')
def deposit(local):
    if local:
        indices='''        int lx=gridIndex.x-ox,ly=gridIndex.y-oy,lz=gridIndex.z-oz;
        if (lx<0) lx+=GRID_SIZE_X;
        if (ly<0) ly+=GRID_SIZE_Y;
        if (lz<0) lz+=GRID_SIZE_Z;
        if (lx>=GRID_SIZE_X) lx-=GRID_SIZE_X;
        if (ly>=GRID_SIZE_Y) ly-=GRID_SIZE_Y;
        if (lz>=GRID_SIZE_Z) lz-=GRID_SIZE_Z;
        if (lx<LX16-4 && ly<LY16-4 && lz<LZ16-4) {
            int base=(lx*LY16+ly)*LZ16+lz+iz;
            for (int ix=0;ix<5;ix++) {
                real dzdx=dz*data[ix].x;
                for (int iy=0;iy<5;iy++) {
                    int index=base+(ix*LY16+iy)*LZ16;
'''
        emit='''                    atomic_add(slab+index,(uint)low);
                    atomic_add(slab+index+VOL16,(uint)high);
                    HIT16(y);'''
    else:
        indices=normal
        emit='''                    atomic_add(words+index,(uint)low);
                    atomic_add(words+index+G16,(uint)high);
                    HIT16(z);
                    HIT16(w);'''
    return indices+'''                real add=dzdx*data[iy].y;
                if (fabs(add)>2.3e-10f) {
                    HIT16(x);
'''+rounding+emit+'''
                }
            }
        }
'''+('''            continue;
        }
''' if local else '')

out=sig+'''        , GLOBAL const int* RESTRICT offsets
#ifdef COUNT16
        , GLOBAL int4* RESTRICT counts
#endif
        ) {
    real3 data[PME_ORDER];
    const real scale = RECIP((real) (PME_ORDER-1));
    GLOBAL uint* words=(GLOBAL uint*)pmeGrid;
#ifdef COUNT16
    int4 tally=(int4)(0);
#endif
#if V16_MODE >= 2
    __local uint slab[2*VOL16];
    for (int tile=GROUP_ID;tile<NT16;tile+=NUM_GROUPS) {
        int ox=tile/(NY16*NZ16)*TX-HALO16;
        int oy=tile/NZ16%NY16*TY-HALO16;
        int oz=tile%NZ16*TZ-HALO16;
        int begin=offsets[tile],end=offsets[tile+1];
        for (int j=LOCAL_ID;j<VOL16;j+=WG16) {
            slab[j]=0;
            slab[j+VOL16]=0;
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        for (int i=begin*5+LOCAL_ID;i<end*5;i+=WG16) {
#else
        for (int i=GLOBAL_ID;i<NUM_ATOMS*5;i+=GLOBAL_SIZE) {
#endif
        int atom=pmeAtomGridIndex[i/5].x;
'''+setup+'''        int iz=i%5;
'''+original+'''#if V16_MODE >= 2
'''+deposit(True)+'''#endif
'''+deposit(False)+'''        }
#if V16_MODE >= 2
        barrier(CLK_LOCAL_MEM_FENCE);
        for (int j=LOCAL_ID;j<VOL16;j+=WG16) {
            uint low=slab[j], high=slab[j+VOL16];
            int x=ox+j/(LY16*LZ16),y=oy+j/LZ16%LY16,z=oz+j%LZ16;
            int index=((x+GRID_SIZE_X)%GRID_SIZE_X*GRID_SIZE_Y+(y+GRID_SIZE_Y)%GRID_SIZE_Y)*GRID_SIZE_Z+(z+GRID_SIZE_Z)%GRID_SIZE_Z;
#if V16_MODE == 2
            if (low|high) {
                atomic_add(words+index,low);
                atomic_add(words+index+G16,high);
                HIT16(z);
                HIT16(w);
            }
#else
            if (low) { atomic_add(words+index,low); HIT16(z); }
            if (high) { atomic_add(words+index+G16,high); HIT16(w); }
#endif
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
#endif
#ifdef COUNT16
    counts[GLOBAL_ID]=tally;
#endif
}

#ifdef USE_FIXED_POINT_CHARGE_SPREADING

'''
t=once(t,kernel,out)
Path('gen/Deposit.cpp').write_text(once(s,cl,t))
