// One 32-lane SIMD group owns three private queues. Each queue can gain
// at most 32 entries before the next capacity check.
inline ushort tailAtom(__local volatile ushort* q, uint3 counts, int paired, int i) {
    int a = counts.x-paired;
    int b = counts.y-paired;
    if (i < a) return q[paired+i];
    if (i < a+b) return q[BUFFER_SIZE+paired+i-a];
    if (i < a+b+counts.z) return q[2*BUFFER_SIZE+i-a-b];
    return NUM_ATOMS;
}

// Only the first tiles are paired. Move <32 remaining columns into
// the unrestricted queue. The last batch may use padding.
inline uint3 flushHalves(__local volatile ushort* q, uint3 counts, int x, int finalBatch,
                         __local volatile uint* tileStart, __global uint* count,
                         __global int* tiles, __global ushort* ids, uint capacity) {
    int lane = get_local_id(0)%32;
    int pairs = min(counts.x, counts.y)/16;
    int n = counts.x + counts.y + counts.z;
    int nt = (n+(finalBatch ? 31 : 0))/32;
    if (nt == 0) return counts;
    if (!lane) *tileStart = ATOMIC_ADD(count, nt);
    SYNC_WARPS;
    uint first = *tileStart;
    if (first+nt <= capacity) {
        if (lane < nt) tiles[first+lane] = x | ((lane < pairs) << 9);
        for (int t=0; t<pairs; ++t)
            ids[(first+t)*32+lane] = q[(lane/16)*BUFFER_SIZE+16*t+(lane%16)];
        for (int t=pairs; t<nt; ++t)
            ids[(first+t)*32+lane] = tailAtom(q, counts, 16*pairs, (t-pairs)*32+lane);
    }
    int left = max(0, n-32*nt);
    ushort keep = tailAtom(q, counts, 16*pairs, (nt-pairs)*32+lane);
    SYNC_WARPS;
    if (lane < left) q[2*BUFFER_SIZE+lane] = keep;
    SYNC_WARPS;
    return (uint3)(0,0,left);
}
