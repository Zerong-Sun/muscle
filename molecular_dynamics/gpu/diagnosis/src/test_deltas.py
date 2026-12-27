"""Compile the lossless codec and reproduce the archived seven-step sample."""
import csv
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

src=Path(__file__).resolve().parent

def replay(base,device=False):
    with np.load(src.parent/'results/v2/motion.npz') as a:
        h=np.array([a['seed'].item(),a['step'][0],len(a['step']),len(a['X'])],'<i4')
        data=h.tobytes()+b''.join(a[k].tobytes() for k in ('box','X','Y','velm','posq'))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'deltas'
        cmd=[os.getenv('CXX','c++'),'-O3','-std=c++17','-Wall','-Wextra','-o',exe]
        subprocess.run([*cmd,src/'deltas.cpp'],check=True)
        sample=subprocess.check_output([exe,'--sample'],input=data)
        with (base/'local.csv').open() as f:
            expected=[r for r in csv.DictReader(f) if r['seed']=='101' and r['start']=='6']
        assert len(expected)==2 and list(csv.DictReader(io.StringIO(sample.decode())))==expected
        if device:
            subprocess.run([*cmd,src/'decode.cpp','-framework','OpenCL'],check=True)
            raw=subprocess.check_output([exe,src/'decode.cl',src/'encode.cl',Path(tmp)/'encode.csv'],input=data)
            with open('encode.csv','xb') as out:out.write((Path(tmp)/'encode.csv').read_bytes())
            with open('decode.csv','xb') as out:out.write(raw)
    print('Lossless slot checks passed')

if __name__=='__main__':
    device='--device' in sys.argv
    replay(Path('.') if device else src.parent/'results/v4',device)
