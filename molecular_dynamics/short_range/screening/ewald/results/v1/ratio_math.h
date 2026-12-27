static inline float32x4_t scale_ratio(float32x4_t r,float32x4_t d) {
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
static inline float32x4_t potential_ratio(float32x4_t r,float32x4_t d) {
    auto p=vdupq_n_f32(-0x1.7852620000000p-1f);
    p=vfmaq_f32(vdupq_n_f32(-0x1.1535860000000p+3f),p,d);
    p=vfmaq_f32(vdupq_n_f32(-0x1.2fb40a0000000p+3f),p,d);
    p=vfmaq_f32(vdupq_n_f32(-0x1.ea1fb00000000p+3f),p,d);
    p=vfmaq_f32(vdupq_n_f32(-0x1.5575180000000p+2f),p,d);
    p=vfmaq_f32(vdupq_n_f32(-0x1.c31f5c0000000p+1f),p,d);
    auto q=vdupq_n_f32(0x1.00727c0000000p+2f);
    q=vfmaq_f32(vdupq_n_f32(0x1.3e359e0000000p+3f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.a0b5940000000p+3f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.4a6f240000000p+3f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.31017e0000000p+2f),q,d);
    q=vfmaq_f32(vdupq_n_f32(0x1.0000000000000p+0f),q,d);
    return vfmaq_f32(vdupq_n_f32(1.f),r,vdivq_f32(p,q));
}
