"""Six arms, balanced position and predecessor, independent performance runs."""
from pathlib import Path
import subprocess
import sys

from bench_fp import batch
from bench_origin import BASE, FAST, V11
from confirm_precision import CHOSEN
from trace_origin import variant
from bench import src

V12=variant(CHOSEN)
SYNC=variant('sync')
FULL=variant('allforce')
NAMES=[BASE,FAST,V11,FULL,SYNC,V12]
LABEL=dict(zip(NAMES,['V2','V10F','V11','AllForce','Sync','V12']))
BATCHES={'short':(173,5000),'extended':(185,10000)}
COMPARE=[(BASE,FAST),(BASE,V11),(BASE,V12),(FAST,V12),(V11,FULL),(V11,SYNC),(V11,V12),(SYNC,V12)]
REFS=[FAST,V11]


def orders(stage):
    import collections
    plans=[]
    # Williams sequences: every directed predecessor occurs once per square.
    for perm in ([(0,1,2,3,4,5),(0,2,1,4,3,5)] if stage=='short' else
                 [(4,0,1,3,2,5),(1,5,2,4,0,3)]):
        for k in range(6):
            plans.append(tuple(NAMES[perm[(k+j)%6]] for j in [0,1,5,2,4,3]))
    pairs=collections.Counter((a,b) for row in plans for a,b in zip(row,row[1:]))
    assert len(pairs)==30 and set(pairs.values())=={2}
    assert all(sum(row[i]==v for row in plans)==2 for i in range(6) for v in NAMES)
    assert len(set(plans))==12 and all(row[::-1] in plans for row in plans)
    return plans


if __name__=='__main__':
    if len(sys.argv)>1:
        from interleave_split import run
        ref=REFS[int(sys.argv[1])]
        run(V12,64,ref,'alternate_'+LABEL[ref]+'.csv')
    else:
        for stage in BATCHES:
            batch(stage,NAMES,BATCHES,orders(stage))
        for i in range(len(REFS)):
            subprocess.run([sys.executable,__file__,str(i)],check=True)
        for mode in ('events','flags'):
            with Path(mode+'.txt').open('x') as log:
                subprocess.run([sys.executable,src/'bench.py',mode,*NAMES],stdout=log,check=True)
        subprocess.run([sys.executable,src/'profile.py'],check=True)
