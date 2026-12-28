"""Re-run the pair scan with list readback and recover its actual rotation bit."""
import csv
from pathlib import Path
import subprocess
import sys

from bench_rounds import NAMES
from bench import env

here = Path(__file__).resolve().parent
name = NAMES[-1]
e = env(name)
e.update(TRACE_PAIR='1', OPENMM_PLUGIN_DIR=str(Path('list').resolve()))
p = subprocess.run([sys.executable, here/'audit_rounds.py','trace',name],
                   check=True, env=e, text=True, capture_output=True)
bits = [line.split(',')[1:] for line in p.stderr.splitlines() if line.startswith('PAIR,')]
with open('trace_'+name+'.csv') as f:
    rows = list(csv.reader(f))
with open('trace.csv','x') as out:
    w = csv.writer(out)
    w.writerow(rows[0]+['rebuilt','rotation','far_bit'])
    assert len(rows)-1==len(bits)==450, (len(rows)-1,len(bits))
    for row,bit in zip(rows[1:],bits):
        assert float(row[1])==float(bit[0])
        w.writerow(row+bit[1:])
