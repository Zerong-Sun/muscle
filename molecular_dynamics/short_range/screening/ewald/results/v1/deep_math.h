static inline float32x4_t scale_deep(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.99999a0000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.1971ae0000000p+16f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.6c24260000000p+14f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.b859ee0000000p+9f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.1af0e40000000p+11f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.4c8c4e0000000p+9f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.8bd4980000000p+6f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.ef99ca0000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.fdde720000000p-3f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.4ee1ca0000000p+15f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.c0dbc00000000p+14f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.7d99ac0000000p+14f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.e3e03e0000000p+12f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.6bc6440000000p+10f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.95ee6a0000000p+7f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.8e94b60000000p+4f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.76b5640000000p+1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
static inline float32x4_t potential_deep(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.99999a0000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(-0x1.08e9fa0000000p+11f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.a742900000000p+9f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.49783e0000000p+7f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.9618080000000p+4f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.30e4c40000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.14e6520000000p+2f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.5b7f5e0000000p-5f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.553a6e0000000p+10f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.2ea0dc0000000p+9f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.21bbce0000000p+9f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.bbc1dc0000000p+7f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.c761720000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.2bc0cc0000000p+3f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.6bef960000000p-1f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
