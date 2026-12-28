#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
    const float envelope = native_exp2(fma(-0x1.4caf9a0000000p+2f,r,-0x1.8e58e60000000p+3f*r2));
    const float factor = envelope*fma(fma(fma(fma(-0x1.5c37620000000p+3f,r2,-0x1.69a7980000000p+2f),r2,0x1.feeb8e0000000p+3f),r2,0x1.cd335e0000000p+1f),r,fma(fma(fma(fma(0x1.0e052c0000000p+2f,r2,0x1.7ad98a0000000p+1f),r2,0x1.1a22060000000p+4f),r2,0x1.e3d5100000000p+3f),r2,0x1.0000000000000p+0f));
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*fma(fma(fma(fma(fma(-0x1.7566720000000p+1f,r2,-0x1.0bdffa0000000p+3f),r2,-0x1.b9ad280000000p+2f),r2,-0x1.7823ce0000000p+1f),r2,0x1.4281de0000000p-4f),r,fma(fma(fma(fma(fma(0x1.406d380000000p-1f,r2,0x1.906dca0000000p+2f),r2,0x1.0a753c0000000p+3f),r2,0x1.1e36e60000000p+2f),r2,0x1.35dea60000000p+1f),r2,0x1.0000000000000p+0f));
#endif

    result[i] = (float2)(erfcAlphaR,factor);
}
