static inline float32x4_t scale_short(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.6000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.d70a3e0000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.dfd1680000000p+13f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.fea75e0000000p+10f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.9582ce0000000p+7f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.1a24580000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.8cdbbc0000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.3eafc40000000p-2f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.2f03340000000p+13f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.acd2e00000000p+12f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.4355960000000p+11f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.a2b7c60000000p+8f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.5172720000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.bd541a0000000p+1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
static inline float32x4_t potential_short(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.6000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.d70a3e0000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.75a20e0000000p+8f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.225e6e0000000p+10f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.f0dd7c0000000p+8f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.caef720000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.73e79a0000000p+4f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.5f186a0000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.e0a03e0000000p-5f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.f1d20a0000000p+9f);
    v1=vfmaq_f32(vdupq_n_f32(0x1.39ee9c0000000p+10f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.5451480000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.21d7d00000000p+7f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.a745c80000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.0e14860000000p+3f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.f253da0000000p-1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
