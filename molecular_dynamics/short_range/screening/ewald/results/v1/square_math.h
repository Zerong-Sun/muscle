static inline float32x4_t scale_square(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.7ae1480000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.a3e8680000000p+7f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.a4eeae0000000p+7f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.2d85ea0000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.83a1f60000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.a8e0fa0000000p-1f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.0891660000000p-1f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.ea47a60000000p+7f);
    v1=vfmaq_f32(vdupq_n_f32(0x1.b14b820000000p+6f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.2f3f660000000p+6f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.0451c00000000p+6f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.1e8d300000000p+4f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.66bd920000000p+1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return vmulq_f32(v0,v0);
}
static inline float32x4_t potential_square(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.7ae1480000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.5336d60000000p+10f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.e188920000000p+8f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.2f28da0000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.84ce1e0000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.03ed7e0000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.0dcfbc0000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.802d9a0000000p-5f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.1d65b40000000p+9f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.6c6a7e0000000p+9f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.06b8060000000p+9f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.82535a0000000p+7f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.99155e0000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.1977ae0000000p+3f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.7786dc0000000p-1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
