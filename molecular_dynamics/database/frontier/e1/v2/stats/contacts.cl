// XYZ is packed as 3 consecutive floats per residue, without float3 padding.
// One work item owns both orientations. Bit 31 requests a float64 host check.
__kernel void contacts(__global const float *xyz, __global uint *counts,
                       const uint frames, const uint width) {
    const size_t i = get_global_id(0);
    const size_t j = get_global_id(1);
    if (i > j) return;
    uint hits = 0, uncertain = 0;
    for (size_t t = 0; t < frames; ++t) {
        float3 delta = vload3(t*width+i, xyz) - vload3(t*width+j, xyz);
        float d2 = dot(delta, delta);
        if (!isfinite(d2) || fabs(d2 - 0.64f) <= 2.0e-6f)
            uncertain = 0x80000000u;
        hits += (uint)(d2 < 0.64f);
    }
    counts[i*width+j] = hits | uncertain;
    if (i != j)
        counts[j*width+i] = hits | uncertain;
}
