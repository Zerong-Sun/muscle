static inline float32x4_t scale_compact(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.7ae1480000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(0x1.6c9ccc0000000p+7f);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.28e5ca0000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.8339ac0000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.a8e8ec0000000p-1f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.0891740000000p-1f),v0,t2);
    auto v1=vdupq_n_f32(0x1.f44fe60000000p+6f);
    v1=vfmaq_f32(vdupq_n_f32(0x1.1715e00000000p+6f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.02e5e40000000p+6f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.1e70500000000p+4f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.66bc5c0000000p+1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return vmulq_f32(v0,v0);
}
static inline float32x4_t potential_compact(float32x4_t r,float32x4_t d) {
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
