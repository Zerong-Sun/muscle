"""Read the V14 integer grid after spread, before reconstruction. No OpenCL code changes."""
from pathlib import Path
s=Path('gen/FastMesh.cpp').read_text()
key='pmeSpreadChargeKernel->execute(cc.getNumAtoms());'
assert s.count(key)==1
s='#include <fstream>\n'+s.replace(key,key+'''
            if (getenv("V16_DUMP")) {
                vector<mm_int2> grid;
                pmeGrid2.download(grid);
                mm_int4 blank(0,0,0,0);
                ofstream dump(getenv("V16_DUMP"), ios::binary | ios::app);
                dump.write((char*)&blank,sizeof(blank));
                dump.write((char*)grid.data(),sizeof(mm_int2)*grid.size());
                if (!dump) throw OpenMMException("V14 dump failed");
            }''')
Path('gen/Audit.cpp').write_text(s)
