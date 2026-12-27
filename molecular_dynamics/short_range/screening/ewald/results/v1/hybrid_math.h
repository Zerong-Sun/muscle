static inline float32x4_t scale_hybrid(float32x4_t r,float32x4_t d) {
    auto p=vdupq_n_f32(0x1.41a9f60000000p+0f);
    p=vfmaq_f32(vdupq_n_f32(-0x1.4b9c960000000p+3f),p,d);
    p=vfmaq_f32(vdupq_n_f32(0x1.be2a660000000p+0f),p,d);
    p=vfmaq_f32(vdupq_n_f32(-0x1.8fe4300000000p+5f),p,d);
    p=vfmaq_f32(vdupq_n_f32(0x1.256b160000000p+3f),p,d);
    p=vfmaq_f32(vdupq_n_f32(-0x1.6ec07e0000000p+4f),p,d);
    auto q=vdupq_n_f32(0x1.64ab740000000p+3f);
    q=vfmaq_f32(vdupq_n_f32(0x1.345cd60000000p+4f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.48a25a0000000p+4f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.b6990e0000000p+3f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.5d055c0000000p+2f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.0000000000000p+0f),q,d);
    return vfmaq_f32(vdupq_n_f32(1.f),vmulq_f32(r,d),vdivq_f32(p,q));
}
static inline float32x4_t potential_hybrid(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.7ae1480000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto v0=vdupq_n_f32(0x1.1cb2cc0000000p+3f);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.835f5c0000000p+5f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.ba9ec40000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.79fa900000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.3334ca0000000p+3f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.8e65e40000000p+1f),v0,t2);
    v0=vfmaq_f32(vdupq_n_f32(0x1.bb82060000000p-3f),v0,t2);
    auto v1=vdupq_n_f32(-0x1.ab7b840000000p+3f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.217e720000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.281fd00000000p+5f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.dc9e920000000p+3f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(0x1.01f15e0000000p+2f),v1,t2);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.b1852c0000000p+0f),v1,t2);
    v0=vfmaq_f32(v0,v1,t);
    return vmulq_f32(v0,v0);
}
