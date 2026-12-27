"""Export the raw records, exact vector implementations, derived tables and plots."""
from pathlib import Path
import sys,subprocess,shutil
src=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve()
out.mkdir(parents=True,exist_ok=True)
if any(out.iterdir()):raise SystemExit(f'{out} is not empty')
for pattern in ['archive/*.csv','archive/loop_*.txt','archive/ns_*.json','archive/verify_*.json','ns_*.log','*_math.h']:
    for p in Path('.').glob(pattern):
        if p.name!='pilot.csv' and p.stat().st_size:shutil.copyfile(p,out/p.name)
for script in ('report','plot'):
    subprocess.run([sys.executable,src/(script+'.py'),out],check=True)
print(out)
