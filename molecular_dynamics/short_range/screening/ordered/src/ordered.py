"""Specialized four-lane CPU probe. Start from the fixed indexed build."""
from pathlib import Path
def edit(f,a,b):
    p=Path(f)
    s=p.read_text()
    assert s.count(a)==1,(f,a)
    p.write_text(s.replace(a,b))
h='include/CpuNeighborList.h'
edit(h,'    bool isDense() const', '''    const std::vector<int>& packedKeys(int i) const { return blockNeighbors[i]; }
    bool isDense() const''')
p='src/CpuNeighborList.cpp'
edit(p,'#include "CpuNeighborList.h"','#include "CpuNeighborList.h"\n#include "openmm/OpenMMException.h"')
edit(p,'    dense = false;', '''    if (numAtoms >= (1<<27) || blockSize != 4 || USE_INDICES || !usePeriodic)
        throw OpenMMException("packed probe requires a periodic four-wide list without indirection");
    dense = false;''')
edit(p,'''        auto& exc = blockExclusions[blockExclusions.size()-1];
        for (int i = 0; i < (int) exc.size(); i++)
            exc[i] |= mask;''','''        for (int& key : blockNeighbors.back())
            key |= mask & 15;''')
edit(p,'    int numBlocks = blockNeighbors.size();','''    // Only these two staging arrays use the original split representation.
    vector<int> ids;
    vector<BlockExclusionMask> masks;
    int numBlocks = blockNeighbors.size();''')
edit(p,'voxels->getNeighbors(blockNeighbors[i],','voxels->getNeighbors(ids,')
edit(p,'sortedAtoms, blockExclusions[i], maxDistance','sortedAtoms, masks, maxDistance')
edit(p,'''        int numNeighbors = blockNeighbors[i].size();
        for (int k = 0; k < numNeighbors; k++) {
            int atomIndex = blockNeighbors[i][k];
            auto thisAtomFlags = atomFlags.find(atomIndex);
            if (thisAtomFlags != atomFlags.end())
                blockExclusions[i][k] |= thisAtomFlags->second;
        }''','''        const size_t count = ids.size();
        auto& keys = blockNeighbors[i];
        if (keys.capacity()<count) keys.reserve(count+count/12+8);
        keys.resize(count);
        for (size_t k=0; k<count; ++k) {
            const int j=ids[k];
            auto match=atomFlags.find(j);
            const int mask=masks[k] | (match==atomFlags.end() ? 0 : match->second);
            keys[k]=(j<<4) | (mask&15);
        }''')
for signature in ('getBlockNeighbors','getBlockExclusions','getNeighborIterator'):
    line='CpuNeighborList::'+signature+'(int blockIndex) const {'
    edit(p,line,line+'\n    if (!dense) throw OpenMMException("packed neighbor list cannot be shared");')
h='include/CpuNonbondedForceFvec.h'
s=Path(h).read_text()
a=s.index('    CpuNeighborList::NeighborIterator neighbors')
b=s.index('        // Compute the distances to the block atoms.',a)
c=s.index('        auto include =',b)
d=s.index('        // Compute the interactions.',c)
geometry=s[b:c]
pre='''    if (neighborList->isDense() || blockSize!=4 || !pme || !periodic || triclinic || cutoffDistance!=1.0f)
        throw OpenMMException("ordered is a probe for the specified four-wide PME system only");
    FVEC partialEnergy = {};
    const auto& keys=neighborList->packedKeys(blockIndex);
    const size_t n=keys.size();
'''
read='''        const int key=keys[off];
        const int atom=key>>4;
'''+geometry+'''        auto include=blendZero(r2<cutoffDistanceSquared,FVEC::expandBitsToMask(~key));
'''
tight=pre+'''    for(size_t off=0;off<n;off++) {
'''+read+'''        if (!any(include)) continue;
'''
batch=pre+'''    // A rejected group overwrites only the next free slot. Consume in increasing order.
    constexpr size_t tile=64;
    struct Hit { FVEC dx,dy,dz,r2; ivec4 mask; };
    Hit hits[tile];
    int atoms[tile];
    for (size_t first=0;first<n;first+=tile) {
        size_t used=0;
        const size_t last=std::min(n,first+tile);
        for (size_t off=first;off<last;++off) {
'''+read+'''            hits[used]={dx,dy,dz,r2,include};
            atoms[used]=atom;
            used+=any(include);
        }
        for (size_t index=0;index<used;++index) {
            const auto& hit=hits[index];
            const auto dx=hit.dx,dy=hit.dy,dz=hit.dz,r2=hit.r2;
            const auto include=hit.mask;
            const int atom=atoms[index];
'''
for name,loop in [('packed',tight),('ordered',batch)]:
    rest=s[d:]
    if name=='ordered': rest=rest.replace('newAtomForce.store(atomForce);','newAtomForce.store(atomForce);\n        }')
    Path(name+'.h').write_text('#include "openmm/OpenMMException.h"\n'+s[:a]+loop+rest)
