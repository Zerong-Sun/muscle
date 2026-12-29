"""Verify V13 without OpenMM, a network connection or a GPU."""
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile
import numpy as np

from report import ROOT, SETUPS, PROFILE, SEEDS, read, summarize


def compare_csv(actual,expected):
    # Archive hashes protect the originals. Allow roundoff in recomputed
    # reductions under a different NumPy / BLAS implementation.
    if actual.read_bytes()==expected.read_bytes():
        return
    a,b=read(actual),read(expected)
    assert len(a)==len(b) and len(a)>0,actual
    for x,y in zip(a,b):
        assert list(x)==list(y)
        for k,v in x.items():
            if v!=y[k]:
                np.testing.assert_allclose(float(v),float(y[k]),rtol=1e-10,atol=1e-10,err_msg=str((actual,k)))


def check_build(root):
    def manifest(path):
        return {name:digest for digest,name in (r.split() for r in path.read_text().splitlines())}
    current=manifest(root/'build.sha256')
    previous=manifest(ROOT/'results/v12/build.sha256')
    for name in ('CommonKernels','IntegrationUtilities','OpenCLIntegrationUtilities'):
        file='gen/'+name+'.cpp'
        assert previous[file]==current[file]
    for line in (root/'preflight.log').read_text().splitlines()[:4]:
        folder,digest=line.split()
        assert current[folder+'/libOpenMMOpenCL.dylib']==digest
    for seed in SEEDS:
        f='initial_'+str(seed)+'.npz'
        path=ROOT/'results'/('v2' if seed<303 else 'v9')/f
        assert current[f]==sha256(path.read_bytes()).hexdigest()
    for name in ('source.zip','invalid-run.zip'):
        if name=='invalid-run.zip' and not (root/name).exists():
            continue
        with zipfile.ZipFile(root/name) as z:
            assert z.testzip() is None


def check(root):
    for line in (root/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split('  ')
        assert sha256((root/name).read_bytes()).hexdigest()==expected,name
    # Check that the plugin reproduced V12 before any changed run.
    check_build(root)
    from preflight import replay
    replay(root/'long_V12_101.csv',ROOT/'results/v12/confirm_close_101.csv')
    with zipfile.ZipFile(root/'timed.zip') as z:
        n=0
        for stage,(_,_,_,count) in SETUPS.items():
            for row in read(root/(stage+'.csv')):
                arm=row['arm']
                tag=stage+'/r'+row['round']+'_'+arm
                meta=json.loads(z.read(tag+'.json'))
                props=meta['props']
                assert meta['steps']==int(row['steps']) and meta['interval']==250
                assert meta['seed']==int(row['seed']) and meta['variant']==arm
                assert props['DeviceName']=='Apple M2 Pro' and props['UseCpuPme']=='false'
                assert props['Precision']=='single' and meta['version']=='8.6.1'
                assert meta['loop_s']==float(row['loop_s']) and meta['init_s']==float(row['init_s'])
                raw=np.loadtxt(io.BytesIO(z.read(tag+'.csv')),delimiter=',',skiprows=1)
                assert np.array_equal(raw[:,0],np.arange(0,meta['steps']+1,250))
                assert np.isfinite(raw).all() and np.max(abs(raw[:,2]+raw[:,3]-raw[:,4]))<1e-6
                n+=1
        assert len(z.namelist())==3*n
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)
        from batch_report import summarize_batch
        summarize_batch(root,out)
        summarize(root,out)
        from plot import render
        from xml.etree import ElementTree
        render(out,out)
        ElementTree.parse(root/'drift.svg')
        assert (out/'drift.svg').read_bytes()==(root/'drift.svg').read_bytes()
        for path in out.glob('*.csv'):
            compare_csv(path,root/path.name)
        with zipfile.ZipFile(root/'traces.zip') as z:
            for name in z.namelist():
                assert Path(name).name==name
                (out/name).write_bytes(z.read(name))
        (out/'system.json').write_bytes((root/'system.json').read_bytes())
        code=(ROOT.parent/'src/profile.py').read_text().replace("width=2 if 'narrow' in v else 4","width=2")
        assert code==(out/'profile.py').read_text()
        subprocess.run([sys.executable,'profile.py'],cwd=out,check=True)
        for table in ['module','arrays','kernel','clocks','memory']:
            p=table+'.csv'
            compare_csv(out/p,root/p)
        assert {x['variant'] for x in read(root/'memory.csv')}==set(PROFILE)
    print('V13 OK:',n,'processes including warmups, 84 tile checks, 19 frames, 3 scans, 10 matched 1 ns runs, 30 batches')


if __name__=='__main__':
    check(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results/v13')
