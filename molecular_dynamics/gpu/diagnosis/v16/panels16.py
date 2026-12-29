"""Prespecified held-out comparisons for V16, baseline and sort-only control."""
import shutil
from pathlib import Path
import subprocess
import sys
from tasks import FIRST, SECOND, bench14, launch, verify, config, ROOT

CANDIDATE='large'
FINAL=['V14',CANDIDATE,'largeSort']
PROBES=FINAL+['long','sparse256','sign']
GRID=['linear','largeSort','small','medium','large','largeHalo','largeSkip','long','sparse256','sign']
STAGES={'pilot':(FIRST,2,2000,101351),'second':(SECOND,2,2000,105119),
        'confirm':(FINAL,12,5000,110221),'sustained':(FINAL,10,25000,115901)}
def repeat():
    path=Path('repeat')
    path.mkdir()
    for arm in FINAL+['long','largeHalo','sparse256']:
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
            subprocess.run([sys.executable,Path(__file__).with_name('accuracy16.py'),'all',*PROBES],check=True)
            readback()
        elif name=='repeat':
            repeat()
        else:
            raise ValueError(name)
