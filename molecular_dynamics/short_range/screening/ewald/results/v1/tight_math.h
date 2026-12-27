static inline float32x4_t scale_tight(float32x4_t r,float32x4_t d) {
    auto t=vsubq_f32(r,vdupq_n_f32(0x1.8000000000000p-2f));
    t=vfmaq_n_f32(t,d,-0x1.7ae1480000000p-2f);
    auto u=vmulq_f32(t,t);
    float32x4_t z0={0x1.0891660000000p-1f,-0x1.66bd920000000p+1f,-0x1.a8e0fa0000000p-1f,0x1.1e8d300000000p+4f};
    asm volatile("" : "+w"(z0));
    float32x4_t z1={0x1.83a1f60000000p+3f,-0x1.0451c00000000p+6f,-0x1.2d85ea0000000p+6f,0x1.2f3f660000000p+6f};
    asm volatile("" : "+w"(z1));
    float32x4_t z2={0x1.a4eeae0000000p+7f,0x1.b14b820000000p+6f,-0x1.a3e8680000000p+7f,-0x1.ea47a60000000p+7f};
    asm volatile("" : "+w"(z2));
    auto a=vdupq_laneq_f32(z2,2);
    a=vfmaq_f32(vdupq_laneq_f32(z2,0),a,u);
    a=vfmaq_f32(vdupq_laneq_f32(z1,2),a,u);
    a=vfmaq_f32(vdupq_laneq_f32(z1,0),a,u);
    a=vfmaq_f32(vdupq_laneq_f32(z0,2),a,u);
    a=vfmaq_f32(vdupq_laneq_f32(z0,0),a,u);
    auto b=vdupq_laneq_f32(z2,3);
    b=vfmaq_f32(vdupq_laneq_f32(z2,1),b,u);
    b=vfmaq_f32(vdupq_laneq_f32(z1,3),b,u);
    b=vfmaq_f32(vdupq_laneq_f32(z1,1),b,u);
    b=vfmaq_f32(vdupq_laneq_f32(z0,3),b,u);
    b=vfmaq_f32(vdupq_laneq_f32(z0,1),b,u);
    auto v0=vfmaq_f32(a,b,t);
    return vmulq_f32(v0,v0);
}
static inline float32x4_t potential_tight(float32x4_t r,float32x4_t d) {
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
