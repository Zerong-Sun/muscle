"""Compile and replay one archived window without the OpenMM or GPU runtime."""
import csv
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

src=Path(__file__).resolve().parent
args=[s for s in sys.argv[1:] if s!='--device']
base=Path(args[0]) if args else src.parent/'results/v2'
with np.load(base/'motion.npz') as sample:
    h=np.array([sample['seed'].item(),sample['step'][0],len(sample['step']),len(sample['X'])],'<i4')
    data=h.tobytes()+b''.join(sample[k].tobytes() for k in ['box','X','Y','velm','posq'])
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'predict'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',src/'predict.cpp','-o',exe],check=True)
    actual=subprocess.check_output([exe,'--sample'],input=data)
rows=list(csv.DictReader(io.StringIO(actual.decode())))
expected=[r for r in csv.DictReader(open(base/'predict.csv')) if r['seed']=='101' and r['start']=='6']
assert len(expected)==28 and rows==expected
print('7 steps, 4 models, all counts and schedules match')

if '--device' in sys.argv:
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'replay'
        subprocess.run(['clang++','-O3','-std=c++17',src/'replay.cpp','-framework','OpenCL','-o',exe],check=True)
        result=subprocess.check_output([exe,src/'replay.cl'],input=data)
        with open('replay.csv','xb') as out:
            out.write(result)
