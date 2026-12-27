"""Instrument single-thread builds only. Order includes block, four i IDs, j and mask."""
from pathlib import Path
import sys
packed=sys.argv[1]=='ordered'
p=Path('include/CpuNonbondedForceFvec.h')
s=Path('ordered.h' if packed else 'fixed.h').read_text()
pre='''
#include <vector>
#include <cstdint>
static std::vector<uint16_t> events;
static uint64_t measures[3];
extern "C" uint64_t* auditReset(){
    events.clear();
    measures[0]=measures[1]=measures[2]=0;
    return measures;
}
extern "C" uint16_t* auditRead(){return events.data();}
'''
marker='    FVEC partialEnergy = {};'
assert s.count(marker)==1
account='''    const auto& outer=neighborList->packedKeys(blockIndex);
    measures[0]+=outer.size();
    measures[1]+=outer.capacity()*sizeof(int);''' if packed else '''    const auto& outer=neighborList->getBlockNeighbors(blockIndex);
    measures[0]+=outer.size();
    measures[1]+=outer.capacity()*sizeof(int)+neighborList->getBlockExclusions(blockIndex).capacity()*sizeof(int16_t);'''
s=s.replace(marker,marker+'\n'+account)
marker='        // Compute the interactions.'
assert s.count(marker)==1
s=s.replace(marker,'''        measures[2]++;
        events.push_back(blockIndex);
        int validBits=0;
        for (int v=0;v<4;v++) {
            events.push_back(blockAtom[v]);
            if (include[v]) validBits|=1<<v;
        }
        events.push_back(atom);
        events.push_back(validBits);
'''+marker)
p.write_text(pre+s)
