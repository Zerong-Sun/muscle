#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
    const float envelope = native_exp2(fma(-0x1.5fc96a0000000p+2f,r,-0x1.9d30180000000p+3f*r2));
    const float factor = envelope*fma(fma(fma(fma(-0x1.7bb8a00000000p+4f,r2,-0x1.2600560000000p+4f),r2,0x1.34cca60000000p+4f),r2,0x1.e7ae160000000p+1f),r,fma(fma(fma(0x1.4ac0900000000p+5f,r2,0x1.0fcadc0000000p+5f),r2,0x1.0437b40000000p+4f),r2,0x1.0000000000000p+0f));
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*fma(fma(fma(-0x1.536a640000000p+0f,r2,-0x1.dfdfbe0000000p+0f),r2,0x1.264b220000000p-2f),r,fma(fma(0x1.4bc43e0000000p+1f,r2,0x1.5d9dde0000000p+1f),r2,0x1.0000000000000p+0f));
#endif

    result[i] = (float2)(erfcAlphaR,factor);
}
