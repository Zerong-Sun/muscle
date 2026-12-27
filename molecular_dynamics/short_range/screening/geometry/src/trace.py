"""Separate per-block counters for the four-thread, seed-101 production setup."""
from pathlib import Path
p=Path('src/CpuNonbondedForce.cpp')
text=p.read_text()
if 'emitGeometry' not in text:
    token='    // Combine the energies from all the threads.'
    assert text.count(token)==1
    p.write_text('extern "C" void emitGeometry(int);\n'+text.replace(token,'    emitGeometry(neighborList->getNumBlocks());\n'+token))
p=Path('include/CpuNonbondedForceFvec.h')
text=p.read_text()
pre='''#include <cstdio>
#include <cstdlib>
struct alignas(64) WorkCounters { long long m[8]; };
static WorkCounters perBlock[2217];
extern "C" void emitGeometry(int n){
    if(n!=2217) std::abort();
    long long sum[8]={};
    for(int b=0;b<n;b++)for(int i=0;i<8;i++) sum[i]+=perBlock[b].m[i];
    std::fprintf(stderr,"G");
    for(auto val:sum)std::fprintf(stderr,",%lld",val);
    std::fprintf(stderr,"\\n");
}
'''
for a,b in [
 ('    const auto& d=neighborList->motion2;', '''    if (blockIndex>=2217) std::abort();
    auto& m=perBlock[blockIndex].m;
    for (auto& c:m) c=0;
    m[0]=outer.size(); m[1]=outer.capacity()*4;
    if(view.bin==-1) m[6]=outer.size();
    const auto& d=neighborList->motion2;'''),
 ('        size_t k=0,w=0;', '        m[4]+=count;\n        size_t k=0,w=0;'),
 ('        int* to=keys;', '        view.bin=bin; m[4]+=count;\n        int* to=keys;'),
 ('    const size_t n=view.used;', '    m[5]+=view.list.capacity()*4;\n    const size_t n=view.used;'),
 ('        const int key=keys[off];','        ++m[3];\n        const int key=keys[off];'),
 ('        // Compute the interactions.', '''        ++m[2];
        for(int t=0;t<4;t++)m[7]+=include[t]!=0;
        // Compute the interactions.''')]:
    text=text.replace(a,b)
p.write_text(pre+text)
