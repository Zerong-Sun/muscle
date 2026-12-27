// Orthorhombic geometry check only. One work group per tile, one lane per Y.
// Host builds the table. The device sees only initial data and this step.
inline float3 image(float3 u, float3 box) {
    return u-box*rint(u/box);
}

__kernel void levels(__global const float4* start, __global const float4* x,
                     __global const float4* velm, float4 box, __global uchar* bins) {
    int a=get_global_id(0);
    if (a>=8867) {
        bins[a]=0;
        return;
    }
    float3 delta=image(x[a].xyz-start[a].xyz,box.xyz);
    float3 shift=.004f*velm[a].xyz;
    float radius=velm[a].w>.5f ? .027f : .009f;
    if (dot(shift,shift)>radius*radius) shift=(float3)(0);
    // Signal that a new outer list is required. The host checks this before use.
    bins[a]=dot(delta,delta)>.07f*.07f ? 255 :
        convert_uchar_sat_rtz(fmin(30.f,8.f*length(delta-shift)/radius));
}

__kernel void check(__global const float4* x, __global const uint* header,
                    __global const ushort* Y, __global const uchar* bins,
                    float4 box, int full, __global uint* hits, __global uint* masks) {
    int k=get_group_id(0), j=get_local_id(0);
    uint h=header[k];
    int base=32*(h&511), b=Y[32*k+j];
    __local uint peak[32];
    __local float4 p[32];
    p[j]=x[base+j];
    peak[j]=max(bins[base+j],bins[b]);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(int n=16;n;n/=2) {
        if (j<n) peak[j]=max(peak[j],peak[j+n]);
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    uint hit=0, mask=0;
    float3 y=x[b].xyz;
    for(int d=0;d<4;d++) {
        if (full || peak[0]>=((h>>(9+5*d))&31u)) {
            mask|=1u<<d;
            int g=(j/8+d)%4;
            for(int r=0;r<8;r++) {
                int i=8*g+(j+8-r)%8;
                float3 u=image(p[i].xyz-y,box.xyz);
                if (base+i<8867 && b<8867 && dot(u,u)<1.f) hit|=1u<<i;
            }
        }
    }
    if (j==0) masks[k]=mask;
    hits[32*k+j]=hit;
}
