"""Fresh seeds after exploration. Keep all timing sequential and outside long runs."""
import shutil
from pathlib import Path
import subprocess
import sys
from tasks import FIRST, SECOND, THIRD, bench14, launch, verify, config, ROOT

CANDIDATE='cubic256'
FINAL=['V14',CANDIDATE,'base256']
PROBES=FINAL+['cubic','full','prep','shared']
STAGES={'pilot':(FIRST,4,2000,71023),'second':(SECOND,4,2000,77761),
        'third':(THIRD,4,2000,84511),'confirm':(FINAL,12,5000,90181),
        'sustained':(FINAL,10,25000,95111)}

def repeat():
    path=Path('repeat')
    path.mkdir()
    for arm in FINAL+['cubic','prep','shared']:
        for mode in ('events','flags'):
            launch(arm,str(path/(mode+'_'+arm)),101,1000,mode=mode)
    for name in ('system.json','profile.py'):
        shutil.copy(name,path/name)
    subprocess.run([sys.executable,'profile.py'],cwd=path,check=True)

def readback():
    path=Path('readback')
    path.mkdir()
    for i in range(8):
        for arm in FINAL[:2][::(-1 if i%2 else 1)]:
            p=path/f'{arm}_{i}.csv'
            log=p.with_suffix('.log')
            with log.open('x') as f:
                subprocess.run([sys.executable,ROOT/'v14/readback.py',arm,p],env=config(arm),
                               stdout=f,stderr=f,check=True)
            verify(log,arm)

if __name__=='__main__':
    for name in sys.argv[1:]:
        if name in ('confirm','sustained'):
            bench14.measure(name,*STAGES[name])
        elif name=='physics':
            subprocess.run([sys.executable,Path(__file__).with_name('accuracy.py'),'all',*PROBES],check=True)
            readback()
        elif name=='repeat':
            repeat()
        else:
            raise ValueError(name)
