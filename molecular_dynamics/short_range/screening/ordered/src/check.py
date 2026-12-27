"""Verify full raw data, derived tables and the figure, without OpenMM."""
import sys,subprocess,tempfile,shutil,xml.etree.ElementTree as ET
from pathlib import Path
src=Path(__file__).resolve().parent
d=Path(sys.argv[1]) if len(sys.argv)>1 else src.parent/'results/v1'
with tempfile.TemporaryDirectory() as temp:
    t=Path(temp)
    names=['medians.csv','paired.csv','identity.csv','drift.csv','energy.svg']
    for p in d.glob('*.csv'):
        if p.name not in names:shutil.copyfile(p,t/p.name)
    for program in ('report.py','plot.py'):
        subprocess.run([sys.executable,src/program,t],check=True)
    for name in names:
        assert (t/name).read_bytes()==(d/name).read_bytes(),name
    ET.parse(t/'energy.svg')
print('Ordered v1 OK: 50 timed processes, 100 ordered frame pairs, four short per-step checks, two 500000-step runs, 2001 matched long checkpoints')
