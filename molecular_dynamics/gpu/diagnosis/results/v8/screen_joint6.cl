#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
    const float envelope = native_exp2(fma(-0x1.73f2d00000000p+2f,r,-0x1.a802d60000000p+3f*r2));
    const float factor = envelope*fma(fma(fma(0x1.0fcfba0000000p+4f,r2,0x1.8f82c00000000p+4f),r2,0x1.01d0a60000000p+2f),r,fma(fma(fma(0x1.1c46ce0000000p+4f,r2,0x1.1a6b780000000p+5f),r2,0x1.14c6980000000p+4f),r2,0x1.0000000000000p+0f));
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*fma(fma(fma(fma(fma(-0x1.88994c0000000p+1f,r2,-0x1.1134b60000000p+3f),r2,-0x1.8f1f960000000p+2f),r2,-0x1.9bd3480000000p+0f),r2,0x1.0208680000000p-1f),r,fma(fma(fma(fma(fma(0x1.5709a60000000p-1f,r2,0x1.9d478a0000000p+2f),r2,0x1.05bc2c0000000p+3f),r2,0x1.41005e0000000p+2f),r2,0x1.8cdf760000000p+1f),r2,0x1.0000000000000p+0f));
#endif

    result[i] = (float2)(erfcAlphaR,factor);
}
