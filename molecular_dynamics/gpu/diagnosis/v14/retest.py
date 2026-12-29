"""Repeat both entire paired panels after the long runs, keeping original rows."""
from bench14 import measure, device
from model import FINAL

if __name__=='__main__':
    measure('repeat10',FINAL,12,5000,63071)
    measure('repeat20',FINAL,8,10000,66023)
    from pathlib import Path
    from runmesh import launch,trials
    import subprocess,sys,shutil
    d=Path('repeat_trace')
    d.mkdir()
    for arm in [*FINAL,'regular','lazy','slower','tickrare']:
        for mode in ('events','flags'):
            launch(arm,str(d/(mode+'_'+arm)),101,1000,mode=mode)
    for name in ['system.json','profile.py']:
        shutil.copy(name,d/name)
    subprocess.run([sys.executable,'profile.py'],cwd=d,check=True)
    from readback import panel
    panel()
