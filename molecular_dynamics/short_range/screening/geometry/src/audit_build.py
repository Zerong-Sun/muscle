"""Instrument the actual SIMD template. Only for a one-thread Context."""
from pathlib import Path
import sys
name=sys.argv[1]
p=Path('include/CpuNonbondedForceFvec.h')
s=p.read_text()
assert s.count('        // Compute the interactions.')==1
s='''#include <vector>
#include <cstdint>
static std::vector<uint16_t> events;
static uint64_t measures[24];
extern "C" uint64_t* auditReset(){
    events.clear();
    for(auto& v:measures) v=0;
    return measures;
}
extern "C" uint16_t* auditRead(){return events.data();}
'''+s
s=s.replace('    const auto& d=neighborList->motion2;', '''    measures[0]+=outer.size();
    measures[1]+=outer.capacity()*sizeof(int);
    if(view.bin==-1) measures[6]+=outer.size();
    const auto& d=neighborList->motion2;''')
s=s.replace('        size_t k=0,w=0;','        size_t k=0,w=0;\n        measures[4]+=count;')
s=s.replace('        int* to=keys;', '''        int* to=keys;
        view.bin=bin;
        measures[4]+=count;''')
s=s.replace('            const auto sorted=vqtbl1q_u8','            measures[8+code]++;\n            const auto sorted=vqtbl1q_u8')
s=s.replace('    const size_t n=view.used;','''    const size_t n=view.used;
    measures[5]+=view.list.capacity()*sizeof(int);''')
s=s.replace('        const int key=keys[off];','        measures[3]++;\n        const int key=keys[off];')
s=s.replace('        // Compute the interactions.', '''        measures[2]++;
        events.push_back(blockIndex);
        int validBits=0;
        for (int v=0;v<4;v++) {
            events.push_back(blockAtom[v]);
            if (include[v]) validBits|=1<<v;
        }
        events.push_back(atom);
        events.push_back(validBits);
        // Compute the interactions.''')
p.write_text(s)
