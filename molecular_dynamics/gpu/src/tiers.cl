// One local queue for each activation level. Never store a column twice.
// The two remainders only share a tile at the end of this X block.
inline uint flushLevels(__local volatile ushort* q, uint counts, int x, int final,
                        __local volatile uint* first, __global uint* count,
                        __global int* tiles, __global ushort* ids, uint capacity) {
    uint lane = get_local_id(0)&31;
    uint a = counts&65535, b = counts>>16;
    uint nA = a/32, nB = b/32;
    uint n = final ? (a+b+31)/32 : nA+nB;
    if (n == 0) return counts;
    if (!lane) *first = ATOMIC_ADD(count, n);
    SYNC_WARPS;
    uint base = *first;
    uint ra = a&31, rb = b&31;
    if (base+n <= capacity) {
        if (lane < n) {
            // Order full late tiles first. A partial tile is late only if
            // every real column in it belongs to the late queue.
            int late = lane < nB || (lane >= nA+nB && (lane-nA-nB)*32 >= ra);
            tiles[base+lane] = x | (late<<9);
        }
        for (uint i=0; i<nB; ++i)
            ids[(base+i)*32+lane] = q[BUFFER_SIZE+i*32+lane];
        for (uint i=0; i<nA; ++i)
            ids[(base+nB+i)*32+lane] = q[i*32+lane];
        for (uint i=nA+nB; i<n; ++i) {
            uint j = (i-nA-nB)*32+lane;
            ids[(base+i)*32+lane] = j<ra ? q[nA*32+j] :
                         (j<ra+rb ? q[BUFFER_SIZE+nB*32+j-ra] : NUM_ATOMS);
        }
    }
    if (!final) {
        ushort ka = lane < ra ? q[nA*32+lane] : 0;
        ushort kb = lane < rb ? q[BUFFER_SIZE+nB*32+lane] : 0;
        SYNC_WARPS;
        if (lane < ra) q[lane] = ka;
        if (lane < rb) q[BUFFER_SIZE+lane] = kb;
        SYNC_WARPS;
    }
    return ra | (rb<<16);
}
