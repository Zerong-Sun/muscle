"""Time two private CPU builds. Use the same 1 ps integration and energy queries as the v1 profiling job."""
from pathlib import Path
import csv,os,sys,subprocess,time,shutil,json
import numpy as np
root=Path(__file__).resolve().parents[2]
for f in (root/'data/v1').iterdir():shutil.copyfile(f,f.name)
out=Path('ab')
out.mkdir(exist_ok=True)
task=root/'src/openmm_run.py'
with (out/'runs.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('round variant wall_s loop_s last_energy'.split())
    for rep in range(6):
        order=['control','indexed']
        if rep%2:order.reverse()
        for label in order:
            directory=Path(label).resolve()
            env=dict(os.environ,OPENMM_CPU_THREADS='2',OPENMM_PLUGIN_DIR=str(directory))
            env.setdefault('GMX_INC','/opt/homebrew/share/gromacs/top')
            t=time.perf_counter()
            subprocess.run([sys.executable,task,'2','profile'],env=env,check=True)
            elapsed=time.perf_counter()-t
            summary=json.loads(Path('profile2.json').read_text())
            arr=np.loadtxt('profile2.xvg')
            assert arr.shape==(11,2) and np.isfinite(arr).all()
            shutil.copyfile('profile2.xvg',out/(label+str(rep)+'.xvg'))
            w.writerow([rep,label,round(elapsed,6),round(summary['seconds'],6),arr[-1,1]])
            f.flush()
