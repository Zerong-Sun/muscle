"""Transform the preceding indexed OpenMM CPU experiment inside a private build tree."""
from pathlib import Path
def edit(path,old,new):
    p=Path(path)
    s=p.read_text()
    assert s.count(old)==1 or ('data.requestNeighborList(' in old and s.count(old)==2),(path,old[:60])
    p.write_text(s.replace(old,new,1))
h='include/CpuNeighborList.h'
edit(h,'bool isDense() const', '''unsigned long long generation=0;
    bool isDense() const''')
edit('src/CpuNeighborList.cpp','    dense = false;', '    ++generation;\n    dense = false;')
# For this fixed-cell experiment check the sum of the two largest displacement norms
# before every force evaluation. No modulo wrapping of the displacement.
k='src/CpuKernels.cpp'
edit(k,'data.requestNeighborList(nonbondedCutoff, 0.25*nonbondedCutoff, true, exclusions);',
'''const double skin = std::getenv("NB_OUTER") ? std::atof(std::getenv("NB_OUTER")) : 0.25;
        if (!(skin >= 0.025 && skin <= 0.25)) throw OpenMMException("invalid outer skin");
        data.requestNeighborList(nonbondedCutoff, skin, true, exclusions);''')
text=Path(k).read_text()
old=text[text.index('        bool needRecompute = false;'):text.index('        if (needRecompute) {')]
edit(k,old,'''        vector<Vec3>& posData = extractPositions(context);
        double a=0, b=0;
        for (int i=0; i<numParticles; ++i) {
            const auto d=posData[i]-lastPositions[i];
            const double d2=d.dot(d);
            if(d2>a){ b=a; a=d2; } else if(d2>b) b=d2;
        }
        bool needRecompute = sqrt(a)+sqrt(b) >= padding-0.00002;
''')
h='include/CpuNonbondedForce.h'
edit(h,'        bool cutoff;', '''        // Experimental, fixed orthorhombic box only. A single nonbonded force.
        struct alignas(64) Inner {
            std::vector<unsigned> keys;
            size_t used=0;
#ifdef NB_TRACE
            size_t visited=0,active=0,valid=0;
#endif
        };
        std::vector<Inner> inner;
        std::vector<Vec3> reference;
        unsigned long long epoch=0;
        double skin=0;
        bool refresh=false;
        bool cutoff;''')
h='src/CpuNonbondedForce.cpp'
edit(h,'    includeEnergy = (totalEnergy != NULL);','''    includeEnergy = (totalEnergy != NULL);
    skin=std::getenv("NB_INNER") ? std::atof(std::getenv("NB_INNER")) : 0.07;
    if (!(skin>=0 && skin<=0.25) || (skin>0 && skin<0.005) || !pme || triclinic || !periodic ||
        neighborList->isDense() || neighborList->getBlockSize()!=4 || numberOfAtoms>=(1<<28) ||
        cutoffDistance!=1.0f) throw OpenMMException("screening probe requires 4-wide fixed-box PME and 1 nm cutoff");
    const bool changed = epoch!=neighborList->generation;
    epoch=neighborList->generation;
    inner.resize(neighborList->getNumBlocks());
    refresh=false;
    if(skin>0) {
        refresh=changed || reference.size()!=numberOfAtoms;
        if(!refresh){
            double a=0,b=0;
            for(int i=0;i<numberOfAtoms;i++){
                const auto d=atomCoordinates[i]-reference[i];
                const double d2=d.dot(d);
                if(d2>a){ b=a; a=d2; } else if(d2>b) b=d2;
            }
            refresh=sqrt(a)+sqrt(b)>=skin-0.00002;
        }
        if(refresh) reference=atomCoordinates;
    }''')
edit(h,'    // Combine the energies from all the threads.','''#ifdef NB_TRACE
    size_t outerN=0,innerN=0,visited=0,active=0,valid=0;
    for(int i=0;i<inner.size();++i){
        outerN+=neighborList->getBlockNeighbors(i).size();
        innerN+=inner[i].used; visited+=inner[i].visited;
        active+=inner[i].active; valid+=inner[i].valid;
    }
    fprintf(stderr,"TRACE,%d,%d,%zu,%zu,%zu,%zu,%zu\\n",int(changed),int(refresh),outerN,innerN,visited,active,valid);
#endif
    // Combine the energies from all the threads.''')
h='include/CpuNonbondedForceFvec.h'
p=Path(h)
text=p.read_text()
old=text[text.index('    const bool direct ='):text.index('        // Compute the distances to the block atoms.')]
edit(h,old,'''    auto& cache=inner[blockIndex];
#ifdef NB_TRACE
    cache.active=cache.valid=0;
#endif
    auto loop = [&](auto mode) {
        constexpr int path=decltype(mode)::value; // 0: outer only, 1: refresh, 2: reuse
        const auto& ids=neighborList->getBlockNeighbors(blockIndex);
        const auto& masks=neighborList->getBlockExclusions(blockIndex);
        size_t n=path==2 ? cache.used : ids.size();
        if constexpr(path==1) {
            if(cache.keys.size()<n) cache.keys.resize(n);
            cache.used=0;
        }
#ifdef NB_TRACE
        cache.visited=n;
#endif
        for(size_t off=0;off<n;off++) {
        const unsigned key=path==2 ? cache.keys[off] : 0;
        const int atom=path==2 ? int(key>>4) : ids[off];
        const int mask=path==2 ? int(key&15) : int(masks[off]);
''')
edit(h,'        auto include = FVEC::expandBitsToMask(~(direct ? (*masks)[off] : neighbors.getExclusions()));',
'''        const auto allowed=FVEC::expandBitsToMask(~mask);
        if constexpr(path==1) {
            const float reach=static_cast<float>(cutoffDistance+skin);
            const auto near=blendZero(r2<reach*reach,allowed);
            cache.keys[cache.used]=(unsigned(atom)<<4) | unsigned(mask&15);
            cache.used+=any(near);
        }
        auto include=allowed;''')
edit(h,'        // Compute the interactions.','''#ifdef NB_TRACE
        cache.active++;
        for(int t=0;t<4;t++) cache.valid+=include[t]!=0;
#endif
        // Compute the interactions.''')
edit(h,'        newAtomForce.store(atomForce);\n    }','''        newAtomForce.store(atomForce);
        }
    };
    if(skin==0) loop(std::integral_constant<int,0>{});
    else if(refresh) loop(std::integral_constant<int,1>{});
    else loop(std::integral_constant<int,2>{});''')
edit('src/CpuNonbondedForce.cpp', '#include "CpuNonbondedForce.h"', '#include "CpuNonbondedForce.h"\n#include "openmm/OpenMMException.h"')
# The original block PBC selection is valid only for rc, not rc+skin.
# Use a full minimum image for the conservative test alone. Never change force arithmetic.
edit(h,'            const auto near=blendZero(r2<reach*reach,allowed);','''            FVEC safe2=r2;
            if constexpr(PERIODIC_TYPE==NoPeriodic || PERIODIC_TYPE==PeriodicPerAtom) {
                const auto x=dx-round(dx*invBoxSize[0])*boxSize[0];
                const auto y=dy-round(dy*invBoxSize[1])*boxSize[1];
                const auto z=dz-round(dz*invBoxSize[2])*boxSize[2];
                safe2=x*x+y*y+z*z;
            }
            const auto near=blendZero(safe2<reach*reach,allowed);''')
