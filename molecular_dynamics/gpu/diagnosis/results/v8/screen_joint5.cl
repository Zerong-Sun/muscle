#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
    const float envelope = native_exp2(fma(-0x1.0592880000000p+2f,r,-0x1.9800660000000p+3f*r2));
    const float factor = envelope*fma(fma(fma(-0x1.0f69980000000p+3f,r2,0x1.850cf60000000p+2f),r2,0x1.6a9dc80000000p+1f),r,fma(fma(0x1.596f320000000p+3f,r2,0x1.9af63c0000000p+3f),r2,0x1.0000000000000p+0f));
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*fma(fma(fma(fma(fma(-0x1.671e680000000p+2f,r2,-0x1.0a94020000000p+4f),r2,-0x1.9329da0000000p+3f),r2,-0x1.41d21c0000000p+2f),r2,-0x1.6213900000000p-1f),r,fma(fma(fma(fma(fma(0x1.2f286e0000000p+0f,r2,0x1.87f9d40000000p+3f),r2,0x1.04d2220000000p+4f),r2,0x1.0519de0000000p+3f),r2,0x1.6f34a40000000p+1f),r2,0x1.0000000000000p+0f));
#endif

    result[i] = (float2)(erfcAlphaR,factor);
}
