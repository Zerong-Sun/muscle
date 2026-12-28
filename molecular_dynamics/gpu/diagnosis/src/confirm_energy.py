"""V10 optimized execution. Retime independently and repeat every 1 ns run."""
from pathlib import Path
import subprocess
import sys

from bench_fp import batch
from long_energy import ALL, BASE, V9, V10, HERE, launch

FAST = V9+'-compact'
NAMES = [BASE,V9,FAST]
LABEL = dict(zip(NAMES,['V2','V9','V10F']))
BATCHES = {'fast10': (125,5000), 'fast20': (137,10000)}


if __name__=='__main__':
    if sys.argv[1]=='timing':
        for stage in BATCHES:
            batch(stage,NAMES,BATCHES)
        for i in (0,1):
            subprocess.run([sys.executable,__file__,'alternate',str(i)],check=True)
    elif sys.argv[1]=='alternate':
        from interleave_split import run
        ref = NAMES[int(sys.argv[2])]
        run(FAST,64,ref,'fast_vs_'+LABEL[ref]+'.csv')
    elif sys.argv[1]=='long':
        jobs = []
        for i in range(2):
            with open(f'confirm{i}.log','x') as log:
                jobs.append(subprocess.Popen([sys.executable,__file__,'repeat',str(i)],
                                             stdout=log,stderr=subprocess.STDOUT))
        codes = [job.wait() for job in jobs]
        if any(codes):
            raise RuntimeError(codes)
    elif sys.argv[1]=='repeat':
        launch(FAST,ALL[int(sys.argv[2])::2])
    else:
        raise SystemExit('Expected timing or long')
