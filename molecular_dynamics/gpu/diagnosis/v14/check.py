"""Rebuild V14 evidence from the local archive without OpenMM or GPU access."""
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile
import numpy as np
from model import LONG_SEEDS, ARCH, HERE, ROOT, OPTIONS, SEEDS, FINAL
from stats14 import STAGES, read, summarize, longfile
from runmesh import verify
from pack import TABLES


def arithmetic():
    # Signed split including negative terms, near-zero, integer boundaries,
    # cancellation and ties. Run the operations at binary32 precision.
    r=np.random.default_rng(14001)
    edge=np.arange(-16384,16385,dtype=np.float32)*np.float32(2.**-16)
    values=np.r_[edge,np.nextafter(edge,np.float32(-np.inf)),np.nextafter(edge,np.float32(np.inf)),
                 r.uniform(-16,16,100000).astype(np.float32),
                 np.ldexp(r.uniform(-1,1,100000).astype(np.float32),r.integers(-40,5,100000))]
    assert values.dtype==np.float32
    hi=np.trunc(values*np.float32(32768)).astype(np.int32)
    lo=np.trunc((values*np.float32(32768)-hi.astype(np.float32))*np.float32(131072)).astype(np.int32)
    exact=np.trunc(values.astype(np.float64)*2**32).astype(np.int64)
    assert np.array_equal(hi.astype(np.int64)*131072+lo,exact)
    assert 8867*131071<2**31 and 60000*32768<2**31
    return len(values)


def compare(a,b):
    if a.read_bytes()==b.read_bytes():
        return
    x,y=read(a),read(b)
    assert len(x)==len(y)>0
    for i,j in zip(x,y):
        assert list(i)==list(j)
        for k,value in i.items():
            if value!=j[k]:
                np.testing.assert_allclose(float(value),float(j[k]),rtol=1e-9,atol=1e-10,err_msg=str((a,k)))


def builds(root):
    def manifest(p):
        return {name:digest for digest,name in (x.split() for x in p.read_text().splitlines())}
    old=manifest(ARCH/'v13/build.sha256')
    cur=manifest(root/'build.sha256')
    assert cur['v13.cpp']==old['gen/CommonCalcNonbondedForce.cpp']
    for f in ('CommonKernels','IntegrationUtilities','OpenCLIntegrationUtilities'):
        key=f'gen/{f}.cpp'
        assert cur[key]==old[key]
    checked=set()
    for log in ('ready.log','gate.log'):
        for line in (root/log).read_text().splitlines():
            if line.endswith('.dylib'):
                digest,name=line.split()
                assert cur[name]==digest
                if name in old:
                    assert old[name]==digest
                checked.add(name)
    assert len(checked)==6
    for seed in SEEDS:
        f=f'initial_{seed}.npz'
        original=ARCH/('v2' if seed<303 else ('v9' if seed<606 else 'v10'))/f
        assert cur[f]==sha256(original.read_bytes()).hexdigest()
    for phase,arms in [('pre',['V13','copy','direct','both']),('gate',FINAL)]:
        for arm in arms:
            tag=phase+'_'+arm
            verify(root/(tag+'.log'),arm)
            a=read(root/(tag+'_'+arm+'_101.csv'))
            b=read(ARCH/'v13/long_V12_split_101.csv')[:11]
            assert len(a)==11 and a[0]['xv_sha256']==b[0]['xv_sha256']
            if arm!='rarefine':
                assert all(x['xv_sha256']==y['xv_sha256'] for x,y in zip(a,b))
    for i in range(8):
        for arm in FINAL[:2]:
            verify(root/f'readback/{arm}_{i}.log',arm)
    for arm in FINAL:
        for task in ('paths','evaluate'):
            verify(root/f'{task}_{arm}.log',arm)
        for seed in LONG_SEEDS:
            if longfile(root,arm,seed).parent==root:
                verify(root/f'ns_{seed}_{arm}.log',arm)


def timing(root,temp):
    count=0
    with zipfile.ZipFile(root/'timed.zip') as z:
        for stage in STAGES:
            for r in read(root/f'{stage}.csv'):
                arm=r['arm']
                name=stage+'/r'+r['round']+'_'+arm
                p=temp/'run.log'
                p.write_bytes(z.read(name+'.log'))
                verify(p,arm)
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
        assert len(z.namelist())==count*3
    return count


def traces(root,temp):
    with zipfile.ZipFile(root/'events.zip') as z:
        for name in z.namelist():
            p=temp/name
            assert p.resolve().is_relative_to(temp.resolve())
            p.parent.mkdir(parents=True,exist_ok=True)
            p.write_bytes(z.read(name))
    for d in (Path('.'),Path('repeat_trace')):
        path=temp/d
        for meta in path.glob('events_*.json'):
            for mode in ['events','flags']:
                verify(path/(mode+'_'+meta.stem[7:]+'.log'),meta.stem[7:])
        code=(ROOT.parent/'src/profile.py').read_text().replace("width=2 if 'narrow' in v else 4","width=2")
        assert code==(path/'profile.py').read_text()
        subprocess.run([sys.executable,'profile.py'],cwd=path,check=True)
        for name in TABLES:
            compare(path/name,root/d/name)


def check(root):
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ')
        assert sha256((root/name).read_bytes()).hexdigest()==digest,name
    builds(root)
    samples=arithmetic()
    with tempfile.TemporaryDirectory() as t:
        temp=Path(t)
        with zipfile.ZipFile(root/'sample_logs.zip') as z:
            for arm in OPTIONS:
                p=temp/'sample.log'
                p.write_bytes(z.read('sample/'+arm+'.log'))
                verify(p,arm)
        with zipfile.ZipFile(root/'source.zip') as z:
            assert z.testzip() is None
        n=timing(root,temp)
        summarize(root,temp)
        from chart import render
        from xml.etree import ElementTree
        render(root,temp)
        ElementTree.parse(root/'timing.svg')
        assert (temp/'timing.svg').read_bytes()==(root/'timing.svg').read_bytes()
        for p in temp.glob('*.csv'):
            compare(p,root/p.name)
        traces(root,temp)
    print(f'V14 OK: {samples} fixed-point inputs, {len(OPTIONS)} variants, {n} process records, 16 frames, 24 work paths, {len(LONG_SEEDS)} matched triples of 1 ns')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Requires assertions enabled')
    check(Path(sys.argv[1]) if len(sys.argv)>1 else ARCH/'v14')
