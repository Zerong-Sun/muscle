static inline float32x4_t scale_quad(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.6000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.b851ec0000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto t4=vmulq_f32(t2,t2);
    auto v0=vdupq_n_f32(0x1.01ff960000000p+15f);
    v0=vfmaq_f32(vdupq_n_f32(0x1.4e34a80000000p+9f),v0,t4);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.02fd940000000p+6f),v0,t4);
    v0=vfmaq_f32(vdupq_n_f32(0x1.51a7720000000p-2f),v0,t4);
    auto v1=vdupq_n_f32(0x1.7381ac0000000p+14f);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.e26c0e0000000p+12f),v1,t4);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.5e17780000000p+8f),v1,t4);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.b368f60000000p+1f),v1,t4);
    auto v2=vdupq_n_f32(-0x1.4dda0a0000000p+13f);
    v2=vfmaq_f32(vdupq_n_f32(0x1.12db940000000p+8f),v2,t4);
    v2=vfmaq_f32(vdupq_n_f32(0x1.602f260000000p+2f),v2,t4);
    auto v3=vdupq_n_f32(0x1.142a160000000p+13f);
    v3=vfmaq_f32(vdupq_n_f32(0x1.0de4240000000p+11f),v3,t4);
    v3=vfmaq_f32(vdupq_n_f32(0x1.31ff700000000p+5f),v3,t4);
    v0=vfmaq_f32(v0,v2,t2);
    v1=vfmaq_f32(v1,v3,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
static inline float32x4_t potential_quad(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.6000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.b851ec0000000p-2f);
    auto t2=vmulq_f32(t,t);
    auto t4=vmulq_f32(t2,t2);
    auto v0=vdupq_n_f32(-0x1.5962960000000p+10f);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.84d3060000000p+8f),v0,t4);
    v0=vfmaq_f32(vdupq_n_f32(-0x1.44c07a0000000p+4f),v0,t4);
    v0=vfmaq_f32(vdupq_n_f32(0x1.05fa6c0000000p-4f),v0,t4);
    auto v1=vdupq_n_f32(-0x1.83860a0000000p+10f);
    v1=vfmaq_f32(vdupq_n_f32(0x1.6236b40000000p+7f),v1,t4);
    v1=vfmaq_f32(vdupq_n_f32(0x1.9541140000000p+5f),v1,t4);
    v1=vfmaq_f32(vdupq_n_f32(-0x1.fb871c0000000p-1f),v1,t4);
    auto v2=vdupq_n_f32(0x1.188e3e0000000p+10f);
    v2=vfmaq_f32(vdupq_n_f32(0x1.64372c0000000p+6f),v2,t4);
    v2=vfmaq_f32(vdupq_n_f32(0x1.533d980000000p+2f),v2,t4);
    auto v3=vdupq_n_f32(0x1.2184fe0000000p+9f);
    v3=vfmaq_f32(vdupq_n_f32(-0x1.42253c0000000p+7f),v3,t4);
    v3=vfmaq_f32(vdupq_n_f32(-0x1.00c3c40000000p+3f),v3,t4);
    v0=vfmaq_f32(v0,v2,t2);
    v1=vfmaq_f32(v1,v3,t2);
    v0=vfmaq_f32(v0,v1,t);
    return v0;
}
