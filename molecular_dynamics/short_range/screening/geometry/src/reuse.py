"""Reuse the AABB lower bound or the refined nearest distance during voxel enumeration."""
from pathlib import Path
p=Path('src/CpuNeighborList.cpp')
s=p.read_text()
a=s.index('        const fvec4 ax(blockAtomX.data()')
b=s.index('        const size_t count = ids.size();',a)
s=s[:a]+s[b:]
a=s.index('            const float* r=atomLocations+4*j;')
b=s.index('            keys[k]=(code',a)
s=s[:a]+'''            const int code=ids[k]>>16;
'''+s[b:]
s=s.replace('const int j=ids[k];','const int j=ids[k]&65535;')
s=s.replace('                        if (dSquared > refineCutoffSquared)', '''                        // Clamp to 1.25 nm. For nonwrapped per-pair shortcuts a closer
                        // periodic image outside the searched range cannot enter the list.
                        float lower=dSquared;
                        if (dSquared > refineCutoffSquared)''')
s=s.replace('                                fvec4 r2 = dx*dx + dy*dy + dz*dz;','''                                fvec4 r2 = dx*dx + dy*dy + dz*dz;
                                lower=vminvq_f32(r2);''')
s=s.replace('neighbors.push_back(sortedAtoms[sortedIndex]);','''// For skipped periodic wrapping, bound distances to all nonzero images
                        // by the smallest distance of a block face to a box face.
                        if (!periodicRectangular) lower=min(lower,faceBound2);
                        const int code=min(800,int(512*lower));
                        neighbors.push_back((code<<16) | sortedAtoms[sortedIndex]);''')
s=s.replace('        blockCenter.store(centerPos);','''        blockCenter.store(centerPos);
        float faceBound=1.25f;
        for(int t=0;t<3;t++) faceBound=min(faceBound,min(centerPos[t],periodicBoxSize[t]-centerPos[t])-blockWidth[t]);
        const float faceBound2=max(0.0f,faceBound)*max(0.0f,faceBound);''')
assert s.count('lower=vminvq_f32')==1 and s.count('const int code=min(800')==1
p.write_text(s)
