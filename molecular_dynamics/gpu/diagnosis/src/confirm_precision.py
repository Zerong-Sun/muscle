"""Long runs, timing measured separately. Each launched trajectory is uninterrupted."""
from pathlib import Path
import subprocess
import sys

from long_precision import SEEDS, batch
from trace_origin import PILOT

CHOSEN='close'
GROUPS={'confirm':([CHOSEN],SEEDS),'compare':(['allforce','sync'],PILOT)}


if __name__=='__main__':
    group=sys.argv[1]
    names,seeds=GROUPS[group]
    if len(sys.argv)>2:
        batch(group,names,seeds[int(sys.argv[2])::2],1000)
    else:
        jobs=[]
        for i in (0,1):
            with Path(f'{group}{i}.log').open('x') as log:
                jobs.append(subprocess.Popen([sys.executable,__file__,group,str(i)],
                                            stdout=log,stderr=subprocess.STDOUT))
        result=[j.wait() for j in jobs]
        if any(result):
            raise RuntimeError(result)
