"""Collect the run records only, leaving intermediate source trees and binary plugins in scratch."""
from pathlib import Path
import sys,subprocess,shutil
src=Path(__file__).resolve().parent
d=Path(sys.argv[1]); d.mkdir(exist_ok=True,parents=True)
for glob in ['bench.csv','confirm.csv','order_*.csv','trace_*.csv','verify_*.csv','masks.csv','time_*.csv','longer_*.csv','ns_*.json','ns_*.csv']:
    for p in Path('archive').glob(glob):
        shutil.copyfile(p,d/p.name)
for v in ['simd','scratch']:
    shutil.copyfile(v+'.log',d/(v+'.log'))
for prog in ['report','plot']:
    subprocess.run([sys.executable,src/(prog+'.py'),d],check=True)
