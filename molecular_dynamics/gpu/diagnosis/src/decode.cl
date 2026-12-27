// Time only maintenance for a known sequence of per-atom promotions.
// Input deltas are in ascending order within each (endpoint, level, side).
inline uint nibble(__global const uchar* bytes, uint i) {
    return (bytes[i/2]>>((i&1)*4))&15;
}
inline void activate(__global uint* graph, uint slot) {
    atomic_or(graph+slot/32,1u<<(slot&31));
}
__kernel void raw(__global const uchar* levels, __global const uint* offsets,
                  __global const uint* ids, __global uint* graph, uint step, uint width) {
    uint a=get_global_id(0);
    if (a>=8867) return;
    uint low=levels[step*8867+a],high=levels[(step+1)*8867+a];
    if (low==high) return;
    uint base=a*width;
    for(uint j=offsets[base+low];j<offsets[base+high];++j) activate(graph,ids[j]);
}
__kernel void coded(__global const uchar* levels, __global const uint* offsets,
                    __global const uchar* ids, __global uint* graph, uint step, uint width,
                    __global const uint* bases) {
    uint a=get_global_id(0);
    if (a>=8867) return;
    uint low=levels[step*8867+a],high=levels[(step+1)*8867+a];
    if (low==high) return;
    for(uint side=0;side<2;side++)for(uint q=low;q<high;q++){
        uint bin=(a+8867*side)*width+q;
        uint pos=offsets[bin];
        if(pos==offsets[bin+1])continue;
        uint left=ids[pos]+256u*ids[pos+1],last=0;
        pos+=2;
        while(left){
            uint n=min(32u,left),mask=0;
            for(uint i=0;i<n;i+=8)mask|=(uint)ids[pos++]<<i;
            uint info=0,data=popcount(mask);
            for(uint i=0;i<n;i++){
                uint gap=1;
                if(mask&(1u<<i)){
                    uint code=nibble(ids+pos,info++);
                    if(code>=8)gap=code-6;
                    else{
                        gap=0;
                        for(uint t=0;t<=code;++t)gap|=nibble(ids+pos,data++)<<(4*t);
                    }
                }
                last+=gap;
                uint u=last-1;
                uint col=side ? u>>5 : u+bases[a/32];
                uint row=side ? u&31 : a&31;
                activate(graph,((col>>5)<<10)+(((col-row)&31)<<5)+row);
            }
            pos+=(data+1)/2;
            left-=n;
        }
    }
}
