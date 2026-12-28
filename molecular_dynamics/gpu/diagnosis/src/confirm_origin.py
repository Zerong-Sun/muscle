"""Eleven paired 1 ns trajectories, timing in separate processes afterwards."""
import subprocess
import sys
from pathlib import Path

from trace_origin import batch
from long_origin import CHOSEN, SEEDS


if __name__=='__main__':
    if len(sys.argv)>1:
        batch('long',[CHOSEN],SEEDS[int(sys.argv[1])::2],1000)
    else:
        jobs = []
        for i in range(2):
            with Path(f'long{i}.log').open('x') as out:
                jobs.append(subprocess.Popen([sys.executable,__file__,str(i)],stdout=out,stderr=subprocess.STDOUT))
        status = [job.wait() for job in jobs]
        if any(status):
            raise RuntimeError(status)
