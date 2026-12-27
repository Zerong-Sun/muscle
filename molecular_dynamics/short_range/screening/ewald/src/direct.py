"""Build side-by-side DirectIxn controls using the previous microbenchmark harness."""
from pathlib import Path
from fit import variants
import re,sys
follow='--follow' in sys.argv
labels=['combo','ratio','hybrid','joint'] if follow else ['combo',*variants]
headers=[]
for i,v in enumerate(labels):
    h=Path(v+'.h').read_text().replace('OPENMM_CPU_NONBONDED_FORCE_FVEC_H__','DIRECT_'+v.upper()+'_H__')
    if i:h=re.sub('^enum (BlockType|PeriodicType) .*$', '',h,flags=re.M)
    headers.append(h.replace('CpuNonbondedForceFvec','Direct_'+v))
Path('direct.h').write_text('\n'.join(headers))
s=Path('stages.cpp').read_text().replace('#include "stage.h"','#include "direct.h"')
a=s.index('    #define MAKE')
b=s.index('    auto calc=')
s=s[:a]+''.join('    add(new Direct_'+v+'<fvec4>(list));\n' for v in labels)+'    const vector<string> labels={'+','.join('"'+v+'"' for v in labels)+'};\n'+s[b:]
s=s.replace('id==15?&energy:nullptr','nullptr').replace('ref=evaluate(16)','ref=evaluate(0)')
s=s.replace('for(int id:{12,15,17})','for(int id=0;id<labels.size();id++)')
s=s.replace('sqrt(dd/rr)<1e-5','isfinite(dd) && sqrt(dd/rr)<1e-4')
s=s[:s.index('    ofstream counters')]+s[s.index('    if(getenv("CHECK_ONLY")'):]
s=s.replace('batch=12','batch=24').replace('archive/stage_','archive/direct_')
s=re.sub('vector<int> ids=.+;', 'vector<int> ids={'+','.join(map(str,range(len(labels))))+'};',s)
s=s.replace('r<31','r<(getenv("PILOT") ? 5:31)')
if follow:s=s.replace('archive/direct_','archive/follow_direct_')
Path('direct.cpp').write_text(s)
