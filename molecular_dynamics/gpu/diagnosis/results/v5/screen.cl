inline float original(float r) {
    float z = fma(-0x1.7ae1480000000p-2f, r*r, r-0x1.8000000000000p-2f);
    float zz = z*z;
    float v = fma(fma(fma(fma(fma(fma(-0x1.ea47a60000000p+7f, zz, 0x1.b14b820000000p+6f), zz, 0x1.2f3f660000000p+6f), zz, -0x1.0451c00000000p+6f), zz, 0x1.1e8d300000000p+4f), zz, -0x1.66bd920000000p+1f), z, fma(fma(fma(fma(fma(-0x1.a3e8680000000p+7f, zz, 0x1.a4eeae0000000p+7f), zz, -0x1.2d85ea0000000p+6f), zz, 0x1.83a1f60000000p+3f), zz, -0x1.a8e0fa0000000p-1f), zz, 0x1.0891660000000p-1f));
    return v*v;
}
inline float far8(float r) {
    float z = r-0x1.8000000000000p-1f;
    float zz = z*z;
    float v = fma(fma(fma(fma(-0x1.8f07bc0000000p+2f, zz, 0x1.a5049a0000000p+2f), zz, -0x1.c626b00000000p+0f), zz, -0x1.7839be0000000p-1f), z, fma(fma(fma(fma(0x1.36db260000000p+3f, zz, -0x1.fc51aa0000000p+1f), zz, -0x1.03d91e0000000p+1f), zz, 0x1.eaf3da0000000p+0f), zz, 0x1.be15f20000000p-4f));
    return v*v;
}
__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = as_float(0x3f000000u+i);
    result[i] = (float2)(original(r), far8(r));
}
