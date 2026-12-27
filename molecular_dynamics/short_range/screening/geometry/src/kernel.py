"""Generate alternative pruning layouts with the original ordered force loop."""
from pathlib import Path
import sys
mode=sys.argv[1]
assert mode in ('scalar','simd','stream','scratch','wide','reuse','block','plain')
s=Path('ordered.h').read_text()
a=s.index('    const auto& keys=neighborList->packedKeys')
b=s.index('    // A rejected group',a)
setup='''    const auto& outer=neighborList->packedKeys(blockIndex);
    auto& view=neighborList->views[blockIndex];
    const auto& d=neighborList->motion2;
    const double local2=std::max(std::max(d[blockAtom[0]],d[blockAtom[1]]),
                                 std::max(d[blockAtom[2]],d[blockAtom[3]]));
    const double reach=std::sqrt(local2)+neighborList->maxMotion;
    constexpr double quantum=QUANTUM;
    const int bin=int(std::ceil(reach/quantum));
    const double radius=1.0+bin*quantum+0.00002;
    const int limit=std::min(2047,int(512*radius*radius));
    const int threshold=(limit<<20)|0xfffff;
    // CACHE
    if (view.bin<bin) {
        view.bin=bin;
        const size_t count=outer.size();
        if(view.list.size()<count) view.list.resize(count+count/12+8);
        size_t k=0,w=0;
        const int* from=outer.data();
        int* to=view.list.data();
'''
perm='''        // Each four-bit mask has a stable byte shuffle, padded with out-of-range indices.
        alignas(16) static constexpr unsigned char perm[16][16]={
ROWS
        };
        static constexpr unsigned char counts[16]={0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4};
        const uint32x4_t bit={1,2,4,8};
        const int32x4_t cutoffVec=vdupq_n_s32(threshold);
        for (;k+4<=count;k+=4) {
            const auto q=vld1q_s32(from+k);
            const auto keep=vcleq_s32(q,cutoffVec);
            const unsigned code=vaddvq_u32(vandq_u32(keep,bit));
            const auto sorted=vqtbl1q_u8(vreinterpretq_u8_s32(q),vld1q_u8(perm[code]));
            vst1q_s32(to+w,vandq_s32(vreinterpretq_s32_u8(sorted),vdupq_n_s32(0xfffff)));
            w+=counts[code];
        }
'''
rows=[]
for i in range(16):
    ix=[b for b in range(16) if i&(1<<(b//4))]
    rows.append('            {'+','.join(map(str,ix+[255]*(16-len(ix))))+'}')
perm=perm.replace('ROWS',',\n'.join(rows))
end='''        for(;k<count;k++){
            const int q=from[k];
            to[w]=q&0xfffff;
            w+=(q<=threshold);
        }
        view.used=w;
    }
    const auto& keys=view.list;
    const size_t n=view.used;
'''
setup=setup.replace('QUANTUM','0.060' if mode in ('wide','reuse') else '0.030')
if mode=='stream':
    setup=setup.replace('if (view.bin<bin)', 'if (true)').replace('0.030','0.001')
out=s[:a]+setup+('' if mode=='scalar' else perm)+end+s[b:]
if mode in ('scratch','block','plain'):
    # Compact to a 64-entry buffer on the stack. No cached view is populated.
    top=setup[:setup.index('    // CACHE')].replace('0.030','0.001')
    tmp='''    const size_t n=outer.size();
    constexpr size_t tile=64;
    int keys[tile];
    struct Hit { FVEC dx,dy,dz,r2; ivec4 mask; };
    Hit hits[tile];
    int atoms[tile];
    for (size_t first=0;first<n;first+=tile) {
        size_t used=0,k=0,w=0;
        const size_t count=std::min(tile,n-first);
        const int* from=outer.data()+first;
        int* to=keys;
'''
    tmp+=('' if mode=='plain' else perm)+end[:end.index('        view.used=w;')]
    tmp+='''        const size_t last=w;
        for (size_t off=0;off<last;++off) {
'''
    out=s[:a]+top+tmp+s[s.index('        const int key=keys[off];'):]
Path('include/CpuNonbondedForceFvec.h').write_text(out)
