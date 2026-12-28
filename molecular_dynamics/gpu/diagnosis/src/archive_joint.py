"""Write V8 in a new directory. Keep unsuccessful trials and generated sources."""
import gzip
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile

from archive_rounds import pack_frames
from joint_report import NAMES, STAGES, summarize
from joint import MODES


def archive(dst):
    dst.mkdir()
    raw=['host.txt','system.json','tiles.csv','audit.csv','long.log','module.csv','kernel.csv',
         'interleave.csv','memory.csv','clocks.csv','arrays.csv','joint.json','device.csv','scout.csv','search.csv']
    for pattern in ('stability_*.csv','pair_*.csv','broad_*.csv','screen_*.cl'):
        raw.extend(Path('.').glob(pattern))
    for v in NAMES:
        for kind in ('events','flags'):
            p=Path(kind+'_'+v+'.json')
            raw.append(p)
            log=p.with_suffix('.log')
            (dst/(log.name+'.gz')).write_bytes(gzip.compress(log.read_bytes(),mtime=0))
    for stage in STAGES:
        raw.append(stage+'.csv')
        with zipfile.ZipFile(dst/(stage+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(Path(stage).glob('r*')):
                z.write(p,p.name)
    for p in raw:
        shutil.copyfile(p,dst/Path(p).name)
    pack_frames(dst,NAMES)
    summarize(dst,dst)
    assert (dst/'analytic.csv').read_bytes()==Path('analytic.csv').read_bytes()
    gpu=Path(__file__).resolve().parents[2]
    with zipfile.ZipFile(dst/'source.zip','x',zipfile.ZIP_DEFLATED) as z:
        for folder in (gpu/'src',gpu/'diagnosis/src'):
            for p in sorted(folder.iterdir()):
                if p.is_file():
                    z.write(p,p.relative_to(gpu))
        z.write(gpu/'diagnosis/results/v5/screen.cl','diagnosis/results/v5/screen.cl')
        for name in ('dual',*MODES):
            z.write('gen/'+name+'.cl')
    with (dst/'SHA256SUMS').open('x') as out:
        for p in sorted(dst.iterdir()):
            if p.name!='SHA256SUMS':
                print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep='  ',file=out)


if __name__=='__main__':
    archive(Path(sys.argv[1]))
