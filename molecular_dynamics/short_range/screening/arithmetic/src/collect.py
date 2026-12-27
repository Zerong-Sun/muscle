"""Export raw evidence to a new folder. Keep prior archived runs intact."""
from pathlib import Path
import shutil,subprocess,sys
src=Path(__file__).resolve().parent
d=Path(sys.argv[1]).resolve()
d.mkdir(parents=True,exist_ok=True)
if any(d.iterdir()):raise SystemExit(f'{d} is not empty')
for pattern in ['archive/*.csv','archive/inner_*.txt','archive/ns_*.json','archive/verify_*.json','ns_*.log']:
    for path in Path('.').glob(pattern):shutil.copyfile(path,d/path.name)
for script in ('report','plot'):
    subprocess.run([sys.executable,src/(script+'.py'),d],check=True)
print(d)
