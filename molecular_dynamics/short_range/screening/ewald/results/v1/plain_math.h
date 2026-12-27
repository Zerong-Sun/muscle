static inline float32x4_t scale_plain(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.0000000000000p-1f));
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(0x1.e37ca40000000p+8f);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.e551cc0000000p+9f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.c9718a0000000p+9f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.e3efb80000000p+8f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.c2651e0000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.5922780000000p+4f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.3c61680000000p+4f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.1447c20000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.729ca00000000p-3f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.324ffe0000000p+9f);
    v1=vfmaq_f32(vdupq_n_f32(0x1.b86c0e0000000p+9f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.abd6660000000p+8f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.8afe360000000p+6f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.0023d60000000p+8f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.2dffc00000000p+7f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.2eecbc0000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.677c740000000p+0f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.80021c0000000p+0f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
static inline float32x4_t potential_plain(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.0000000000000p-1f));
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.91dd720000000p+5f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.682a300000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.1c30240000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.51b2ec0000000p+4f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.a239ca0000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.fae6580000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.25200c0000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.80021a0000000p+0f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.bdb3520000000p-6f),v0,t2);
    auto v1=vdupq_n_f32(0x1.bbb9960000000p+2f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.1909e40000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.c691340000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.6e5b200000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.07fcb40000000p+4f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.34c06c0000000p+1f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.f05fa20000000p+1f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.3ae63c0000000p-2f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
