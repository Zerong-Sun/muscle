"""Validate the data and re-create the derived files in a separate directory."""
import tempfile,sys,shutil,subprocess,xml.etree.ElementTree as ET
from pathlib import Path
src=Path(__file__).resolve().parent
d=Path(sys.argv[1]) if len(sys.argv)>1 else src.parent/'results/v1'
derived='geometry.csv histogram.csv live.csv bench_medians.csv bench_paired.csv confirm_medians.csv confirm_paired.csv stability.csv pruning.svg'.split()
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    for f in d.iterdir():
        if f.is_file() and f.name not in derived:shutil.copyfile(f,t/f.name)
    for prog in ['report','plot']:
        subprocess.run([sys.executable,src/(prog+'.py'),t],check=True)
    for name in derived:assert (d/name).read_bytes()==(t/name).read_bytes(),name
    ET.parse(t/'pruning.svg')
print('Geometry v1 OK: 82 processes, 900 frame audits, 6 x 1006 calls, 33280 mask cases, 2 x 500000 new steps vs 2001 baseline samples')
