#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
    const float envelope = native_exp2(fma(-0x1.605ffa0000000p+2f,r,-0x1.9d4e960000000p+3f*r2));
    const float factor = envelope*fma(fma(fma(fma(fma(fma(-0x1.ab52ba0000000p+5f,r2,-0x1.ab40080000000p+6f),r2,-0x1.29e15a0000000p+5f),r2,0x1.e3e1620000000p+1f),r2,0x1.4815420000000p+4f),r2,0x1.e87ed00000000p+1f),r,fma(fma(fma(fma(fma(fma(0x1.87e0c40000000p+3f,r2,0x1.91b3140000000p+6f),r2,0x1.1b83460000000p+6f),r2,0x1.11e3980000000p+4f),r2,0x1.ab4c580000000p+4f),r2,0x1.03c26c0000000p+4f),r2,0x1.0000000000000p+0f));
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    erfcAlphaR = envelope*fma(fma(fma(fma(fma(-0x1.9083b40000000p+1f,r2,-0x1.18c7ce0000000p+3f),r2,-0x1.b415560000000p+2f),r2,-0x1.29a5220000000p+1f),r2,0x1.2afbae0000000p-2f),r,fma(fma(fma(fma(fma(0x1.5e2e5a0000000p-1f,r2,0x1.a7a4b20000000p+2f),r2,0x1.0d54c20000000p+3f),r2,0x1.308e500000000p+2f),r2,0x1.6469ea0000000p+1f),r2,0x1.0000000000000p+0f));
#endif

    result[i] = (float2)(erfcAlphaR,factor);
}
