"""Offline verification of source hashes, raw observations and paired summaries."""
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile
import numpy as np
from tasks import ROOT, SEEDS, ARCH, MODES, verify
from panels15 import STAGES, FINAL
from report import summarize, read
from pack15 import TABLES

def compare(x,y):
    if x.read_bytes()==y.read_bytes():
        return
    a,b=read(x),read(y)
    assert len(a)==len(b)>0
    for row,expected in zip(a,b):
        assert list(row)==list(expected)
        for field,value in row.items():
            if value!=expected[field]:
                np.testing.assert_allclose(float(value),float(expected[field]),rtol=1e-9,atol=1e-10,
                                           err_msg=str((x,field)))

def manifest(p):
    return {name:h for h,name in (line.split('  ') for line in p.read_text().splitlines())}

def builds(src):
    m=manifest(src/'build.sha256')
    base=manifest(ARCH/'v14/build.sha256')
    for name in ('gen/FastMesh.cpp','fastplugin/libOpenMMOpenCL.dylib','probe/fastplugin/libOpenMMOpenCL.dylib'):
        assert m[name]==base[name]
    assert m['omm.tar.gz']=='ed6496c2a9a351529e573fbb568483266588066695249eb01a2cf74ecc79ea7a'
    for s in SEEDS:
        name=f'initial_{s}.npz'
        assert m[name]==(base[name] if s<=808 else sha256((ARCH/'v11'/name).read_bytes()).hexdigest())
    for family in ['shared','tuned','group']:
        name=family+'plugin/libOpenMMOpenCL.dylib'
        assert len(m[name])==len(m['probe/'+name])==64 and m[name]!=m['probe/'+name]
        assert len(m['gen/'+family.capitalize()+'Mesh.cpp'])==64
    for arm in FINAL[:2]:
        for i in range(8):
            verify(src/f'readback/{arm}_{i}.log',arm)
    with zipfile.ZipFile(src/'source.zip') as z:
        assert z.testzip() is None
        for file in Path(__file__).resolve().parent.iterdir():
            if file.suffix in ('.py','.sh'):
                assert file.read_bytes()==z.read('diagnosis/v15/'+file.name)
    # Packed grid coordinates fit three 6-bit fields, stored exactly in binary32.
    x,y,z=np.indices((42,40,36))
    key=(4096*x+64*y+z).astype(np.float32).astype(np.int32)
    assert np.array_equal(key>>12,x) and np.array_equal((key>>6)&63,y) and np.array_equal(key&63,z)

def timing(src,tmp):
    count=0
    with zipfile.ZipFile(src/'timed.zip') as z:
        for stage in STAGES:
            for r in read(src/f'{stage}.csv'):
                arm=r['arm']
                name=stage+'/r'+r['round']+'_'+arm
                log=tmp/'run.log'
                log.write_bytes(z.read(name+'.log'))
                verify(log,arm)
                meta=json.loads(z.read(name+'.json'))
                assert meta['variant']==arm and meta['version']=='8.6.1'
                assert meta['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
                assert meta['seed']==int(r['seed']) and meta['steps']==int(r['steps'])
                assert meta['loop_s']==float(r['loop_s']) and meta['init_s']==float(r['init_s'])
                props=meta['props']
                assert props['DeviceName']=='Apple M2 Pro' and props['UseCpuPme']=='false' and props['Precision']=='single'
                data=np.loadtxt(io.BytesIO(z.read(name+'.csv')),delimiter=',',skiprows=1)
                assert np.array_equal(data[:,0],np.arange(0,meta['steps']+1,250))
                assert np.isfinite(data).all() and abs(data[:,2]+data[:,3]-data[:,4]).max()<1e-6
                count+=1
        assert len(z.namelist())==3*count
    return count

def events(src,tmp):
    with zipfile.ZipFile(src/'events.zip') as z:
        for name in z.namelist():
            p=tmp/name
            assert p.resolve().is_relative_to(tmp.resolve())
            p.parent.mkdir(parents=True,exist_ok=True)
            p.write_bytes(z.read(name))
    code=(ROOT.parent/'src/profile.py').read_text().replace("width=2 if 'narrow' in v else 4","width=2")
    for folder in ('.','repeat'):
        path=tmp/folder
        arms={p.stem[7:] for p in path.glob('events_*.json')}
        assert arms==(set(MODES) if folder=='.' else set(FINAL+['cubic','prep','shared']))
        for arm in arms:
            for mode in ['events','flags']:
                verify(path/f'{mode}_{arm}.log',arm)
        assert code==(path/'profile.py').read_text()
        subprocess.run([sys.executable,'profile.py'],cwd=path,check=True)
        for name in TABLES:
            compare(path/name,src/folder/name)

def check(src):
    m=manifest(src/'SHA256SUMS')
    assert set(m)=={p.relative_to(src).as_posix() for p in src.rglob('*') if p.is_file() and p.name!='SHA256SUMS'}
    for name,h in m.items():
        assert sha256((src/name).read_bytes()).hexdigest()==h,name
    builds(src)
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        n=timing(src,tmp)
        events(src,tmp)
        summarize(src,tmp)
        from chart15 import render
        render(tmp)
        assert (tmp/"timing.svg").read_bytes()==(src/"timing.svg").read_bytes()
        for name in ('gates','times','pairs','profile','held','derivative','work','readback','drift','means'):
            compare(tmp/(name+'.csv'),src/(name+'.csv'))
    print('V15 OK:',len(m),'files,',n,'processes incl. warmups, 20 frames, 650 path points per arm, 10 x 1 ns paired')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    check(Path(sys.argv[1]) if len(sys.argv)>1 else ARCH/'v15')
