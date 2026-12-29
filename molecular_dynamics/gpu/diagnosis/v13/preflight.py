"""Check the loaded implementation by replaying V12, not by trusting a variant label."""
import csv
from hashlib import sha256
from pathlib import Path
from trials import ARCH
from validate import launch


def signatures(archive, plugin, gen):
    checks=[]
    for line in (archive/'build.sha256').read_text().splitlines():
        expected, name = line.split()
        if Path(name).stem in ('CommonKernels','IntegrationUtilities','OpenCLIntegrationUtilities'):
            assert sha256((gen/Path(name).name).read_bytes()).hexdigest()==expected,name
            checks.append(name)
    assert len(checks)==3
    binary=plugin.read_bytes()
    for tag in ('MD_SYNC','MD_POLISH_TIGHT','MD_CARRY','MD_CM'):
        if tag.encode()+b'\0' not in binary:
            raise ValueError(f'{plugin} lacks {tag}')
    return sha256(binary).hexdigest()


def replay(actual,expected):
    with actual.open() as f,expected.open() as g:
        a=list(csv.DictReader(f))
        b=list(csv.DictReader(g))[:len(a)]
    assert len(a)==len(b)==11
    for i,(x,y) in enumerate(zip(a,b)):
        assert x['xv_sha256']==y['xv_sha256'] and x['ps']==y['ps'],(i,x['ps'])


if __name__=='__main__':
    archive=ARCH/'v12'
    for folder in ('plugin','probe/plugin','pair','list'):
        p=Path(folder)/'libOpenMMOpenCL.dylib'
        print(folder,signatures(archive,p,Path('gen')),flush=True)
    launch('V12',101,5)
    replay(Path('long_V12_101.csv'),archive/'confirm_close_101.csv')
    print('All 11 V12 sampled state hashes reproduced')
