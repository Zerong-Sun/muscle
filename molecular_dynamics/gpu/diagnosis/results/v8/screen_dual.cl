#define INCLUDE_ENERGY 1
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = ((float)i+0.5f)*0x1.0p-23f;
    float r2 = r*r;
    float factor;
    {
    const float z=fma(-0x1.7ae1480000000p-2f,r2,r-0x1.8000000000000p-2f);
    const float z2=z*z;
    const float value=fma(fma(fma(fma(fma(fma(-0x1.ea47a60000000p+7f,z2,0x1.b14b820000000p+6f),z2,0x1.2f3f660000000p+6f),z2,-0x1.0451c00000000p+6f),z2,0x1.1e8d300000000p+4f),z2,-0x1.66bd920000000p+1f),z,fma(fma(fma(fma(fma(-0x1.a3e8680000000p+7f,z2,0x1.a4eeae0000000p+7f),z2,-0x1.2d85ea0000000p+6f),z2,0x1.83a1f60000000p+3f),z2,-0x1.a8e0fa0000000p-1f),z2,0x1.0891660000000p-1f));
    factor=value*value;
    }
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    {
    const float z=fma(-0x1.7ae1480000000p-2f,r2,r-0x1.8000000000000p-2f);
    const float z2=z*z;
    const float value=fma(fma(fma(fma(fma(fma(-0x1.ab7b840000000p+3f,z2,-0x1.217e720000000p+5f),z2,0x1.281fd00000000p+5f),z2,-0x1.dc9e920000000p+3f),z2,0x1.01f15e0000000p+2f),z2,-0x1.b1852c0000000p+0f),z,fma(fma(fma(fma(fma(fma(0x1.1cb2cc0000000p+3f,z2,-0x1.835f5c0000000p+5f),z2,0x1.ba9ec40000000p+3f),z2,0x1.79fa900000000p+3f),z2,-0x1.3334ca0000000p+3f),z2,0x1.8e65e40000000p+1f),z2,0x1.bb82060000000p-3f));
    erfcAlphaR=value*value;
    }
#endif

    result[i] = (float2)(erfcAlphaR,factor);
}
