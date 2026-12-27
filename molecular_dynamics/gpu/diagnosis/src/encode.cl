// Encode already bucketed promotion IDs. The sorted column IDs come from
// visiting a canonical tile stream in (tile, column, row) order.
inline uint digitCount(uint gap) {
    return gap<=9 ? 0u : (35u-clz(gap))/4u;
}
inline uint scan128(__local uint* scratch,uint value) {
    uint i=get_local_id(0);
    scratch[i]=value;
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint d=1;d<128;d*=2){
        uint s=i>=d?scratch[i-d]:0;
        barrier(CLK_LOCAL_MEM_FENCE);
        scratch[i]+=s;
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    return scratch[i]-value;
}

// Stage 1. Compute the size of each bucket and its byte offset within a group.
__kernel void lengths(__global const uint* starts,__global const uint* keys,
                      __global uint* offsets,__global uint* sums,uint bins) {
    __local uint scratch[128];
    uint i=get_global_id(0),bytes=0,prev=0;
    if(i<bins){
        uint start=starts[i],end=starts[i+1];
        if(end>start)bytes=2;
        for(uint k=start;k<end;k+=32){
            uint n=min(32u,end-k),digits=0;
            for(uint j=0;j<n;j++){
                uint key=keys[k+j]+1,gap=key-prev;
                prev=key;
                digits+=(gap!=1)+digitCount(gap);
            }
            bytes+=(n+7)/8+(digits+1)/2;
        }
    }
    uint offset=scan128(scratch,bytes);
    if(i<bins)offsets[i]=offset;
    if(get_local_id(0)==127)sums[get_group_id(0)]=offset+bytes;
}

// Stage 2. A single workgroup scans the block sums.
__kernel void groupOffsets(__global uint* sums,uint groups,__global uint* offsets,uint bins){
    __local uint scratch[128];
    uint span=(groups+127)/128,first=get_local_id(0)*span;
    uint end=min(first+span,groups),total=0;
    for(uint i=first;i<end;i++)total+=sums[i];
    uint base=scan128(scratch,total);
    for(uint i=first;i<end;i++){
        uint t=sums[i];
        sums[i]=base;
        base+=t;
    }
    if(get_local_id(0)==127)offsets[bins]=base;
}
inline void putDigit(__global uchar* ptr,uint i,uint digit){
    if(i&1)ptr[i/2]|=(uchar)(digit<<4);
    else ptr[i/2]=(uchar)digit;
}

// Stage 3. Each thread writes disjoint bytes. The nibble at the
// info/payload boundary may share a byte, so finish all info first.
__kernel void emitCodes(__global const uint* starts,__global const uint* keys,
                        __global uint* offsets,__global const uint* sums,uint bins,
                        __global uchar* payload) {
    uint i=get_global_id(0);
    if(i>=bins)return;
    uint pos=offsets[i]+sums[get_group_id(0)];
    offsets[i]=pos;
    uint start=starts[i],end=starts[i+1],length=end-start;
    if(!length)return;
    payload[pos++]=(uchar)length;
    payload[pos++]=(uchar)(length>>8);
    for(uint k=start;k<end;k+=32){
        uint n=min(32u,end-k),mask=0,info=0;
        uint maskBytes=(n+7)/8;
        __global uchar* stream=payload+pos+maskBytes;
        for(uint j=0;j<n;j++){
            uint gap=keys[k+j]+1-(k+j==start?0:keys[k+j-1]+1);
            if(gap!=1){
                mask|=1u<<j;
                putDigit(stream,info++,gap<=9?gap+6:digitCount(gap)-1);
            }
        }
        for(uint j=0;j<maskBytes;j++)payload[pos++]=(uchar)(mask>>(8*j));
        for(uint j=0;j<n;j++){
            uint gap=keys[k+j]+1-(k+j==start?0:keys[k+j-1]+1);
            if(gap>9)while(gap){
                putDigit(stream,info++,gap&15);
                gap>>=4;
            }
        }
        pos+=(info+1)/2;
    }
}
