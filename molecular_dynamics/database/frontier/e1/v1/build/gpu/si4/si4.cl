// SI4 window adapted from Acellera, see ../../mesh/upstream/LICENSE.
// Orthorhombic single precision. Pack the integer and half-cell cosets
// in x and y, respectively. Charge in e, potentials include K and 1/2.
// The caller clears fixedGrid (4 * BCC_VOL ints) before every spread.
#define BCC_VOL (NX*NY*NZ)
#define BCC_PITCH ((float3)((float)NX/(float)LX,(float)NY/(float)LY,(float)NZ/(float)LZ))
#ifndef BCC_SINGLE_WORD
#define BCC_SINGLE_WORD 0
#endif

inline float3 bccPosition(float3 x) {
    // Center coordinates before scaling, including unwrapped molecules.
    const float3 box=(float3)(LX,LY,LZ);
    return fma(-rint(x/box), box, x)*BCC_PITCH;
}
inline int4 bccIndices(int base, int n) {
    // Coordinates in [-n/2-1/2,n/2] and n >= 8. No positive overflow.
    int4 j=base+(int4)(-1,0,1,2);
    return j + ((j>>31) & n);
}
inline float4 bccWeight(float t, float4* derivative) {
    // d/dt, not d/dx. The coordinate scale is applied once after gathering.
    const float c0=.36671100225322f,c1=-.0092870629087298f,c2=.0047363463727301f;
    const float c3=.0040502984581905f,c4=.0011180515832606f;
    float x=2*t-1, r=x*x, z=(1-r)*(1-r);
    float s=.5f*(c0-t*(1-t))+z*(c1+r*c3);
    float a=.125f-.75f*c0+(.25f*c0-.125f)*r+z*(c2+r*c4);
    float m=.5f*(s+x*a), p=.5f*(s-x*a);
    float dr=4*x, dz=-2*(1-r)*dr;
    float ds=.5f*x+dz*(c1+r*c3)+z*dr*c3;
    float da=(.25f*c0-.125f)*dr+dz*(c2+r*c4)+z*dr*c4;
    float dm=.5f*(ds+2*a+x*da), dp=.5f*(ds-2*a-x*da);
    *derivative=(float4)(dm,-1-2*dm+dp,1+dm-2*dp,dp);
    return (float4)(m,1-t-2*m+p,t+m-2*p,p);
}

KERNEL void bccSpread(GLOBAL const real4* RESTRICT posq, GLOBAL int* RESTRICT fixedGrid) {
    // Four lanes deposit adjacent z columns per atom and coset.
    for (int tid=GLOBAL_ID; tid<8*NUM_ATOMS; tid+=GLOBAL_SIZE) {
        int b=(tid>>2)&1, lane=tid&3;
        float4 pos=posq[tid>>3];
        float3 u=bccPosition(pos.xyz)-.5f*b;
        int3 base=convert_int3_rtn(u);
        float3 dr=u-convert_float3(base);
        int4 ix=bccIndices(base.x,NX)*(NY*NZ), iy=bccIndices(base.y,NY)*NZ;
        int z=bccIndices(base.z,NZ)[lane]+b*BCC_VOL;
        float4 unused;
        float4 wx=bccWeight(dr.x,&unused), wy=bccWeight(dr.y,&unused);
        float qz=pos.w*bccWeight(dr.z,&unused)[lane];
        #pragma unroll
        for (int i=0;i<4;i++) {
            float qx=qz*wx[i];
            #pragma unroll
            for (int j=0;j<4;j++) {
                int id=ix[i]+iy[j]+z;
                float value=qx*wy[j];
#if BCC_SINGLE_WORD
                // Optional 26 fractional bits. Requires |node charge| < 32 e.
                atomic_add(fixedGrid+id,convert_int_rte(value*0x1p26f));
#else
                // 32 fractional bits, two signed sums. For 8867 sites with
                // |q| <= 2 e both sums fit even if every site hits this node.
                float scaled=value*0x1p16f;
                int hi=convert_int_rte(scaled);
                int lo=convert_int_rte((scaled-(float)hi)*0x1p16f);
                atomic_add(fixedGrid+id,hi);
                atomic_add(fixedGrid+2*BCC_VOL+id,lo);
#endif
            }
        }
    }
}

KERNEL void bccFinish(GLOBAL int* RESTRICT fixedGrid, GLOBAL real2* RESTRICT packed) {
    for (int i=GLOBAL_ID;i<BCC_VOL;i+=GLOBAL_SIZE) {
        float2 a=convert_float2((int2)(fixedGrid[i],fixedGrid[i+BCC_VOL]));
#if BCC_SINGLE_WORD
        packed[i]=a*0x1p-26f;
#else
        float2 b=convert_float2((int2)(fixedGrid[i+2*BCC_VOL],fixedGrid[i+3*BCC_VOL]));
        packed[i]=a*0x1p-16f+b*0x1p-32f;
#endif
    }
}

KERNEL void bccGather(GLOBAL const real4* RESTRICT posq, GLOBAL mm_ulong* RESTRICT forceBuffers,
                      GLOBAL const real2* RESTRICT packed) {
    for (int atom=GLOBAL_ID;atom<NUM_ATOMS;atom+=GLOBAL_SIZE) {
        float4 pos=posq[atom];
        float3 u=bccPosition(pos.xyz);
        float3 total=(float3)(0);
        #pragma unroll
        for (int b=0;b<2;b++) {
            float3 g=u-.5f*b;
            int3 base=convert_int3_rtn(g);
            float3 dr=g-convert_float3(base);
            int4 ix=bccIndices(base.x,NX)*(NY*NZ), iy=bccIndices(base.y,NY)*NZ;
            int4 iz=bccIndices(base.z,NZ);
            float4 dx,dy,dz;
            float4 wx=bccWeight(dr.x,&dx), wy=bccWeight(dr.y,&dy), wz=bccWeight(dr.z,&dz);
            #pragma unroll
            for (int i=0;i<4;i++) {
                float4 p,d;
                #pragma unroll
                for (int j=0;j<4;j++) {
                    int row=ix[i]+iy[j];
                    float4 v=(float4)(packed[row+iz.x][b],packed[row+iz.y][b],
                                      packed[row+iz.z][b],packed[row+iz.w][b]);
                    p[j]=dot(v,wz);
                    d[j]=dot(v,dz);
                }
                total.x+=dx[i]*dot(p,wy);
                total.y+=wx[i]*dot(p,dy);
                total.z+=wx[i]*dot(d,wy);
            }
        }
        float3 f=(-pos.w*BCC_PITCH)*total;
#ifdef USE_PME_STREAM
        ATOMIC_ADD(&forceBuffers[atom],(mm_ulong)realToFixedPoint(f.x));
        ATOMIC_ADD(&forceBuffers[atom+PADDED_NUM_ATOMS],(mm_ulong)realToFixedPoint(f.y));
        ATOMIC_ADD(&forceBuffers[atom+2*PADDED_NUM_ATOMS],(mm_ulong)realToFixedPoint(f.z));
#else
        forceBuffers[atom]+=(mm_ulong)realToFixedPoint(f.x);
        forceBuffers[atom+PADDED_NUM_ATOMS]+=(mm_ulong)realToFixedPoint(f.y);
        forceBuffers[atom+2*PADDED_NUM_ATOMS]+=(mm_ulong)realToFixedPoint(f.z);
#endif
    }
}
#undef BCC_VOL
#undef BCC_PITCH
