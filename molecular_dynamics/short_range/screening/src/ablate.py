"""Second balanced end-to-end experiment to separate sorting from distance pruning."""
from pathlib import Path
import os,subprocess,time,sys,json,csv
task=Path(__file__).with_name('md.py')
variants={'indexed':'indexed','strict':'prune','allbins':'shells','shells':'shells'}
with open('archive/ablate.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('round label wall_s loop_s'.split())
    for r,order in enumerate([[0,1,3,2],[1,2,0,3],[2,3,1,0],[3,0,2,1]]):
        for j in order:
            name=list(variants)[j]
            env=dict(os.environ,OPENMM_PLUGIN_DIR=str(Path(variants[name]).resolve()),NB_INNER='0',NB_OUTER='0.25')
            env.pop('NB_ALL_BINS',None)
            if name=='allbins':env['NB_ALL_BINS']='1'
            tag=f'part_{name}_{r}'
            t=time.perf_counter()
            subprocess.run([sys.executable,task,tag,'0','250','50','2'],check=True,env=env)
            wall=time.perf_counter()-t
            w.writerow([r,name,round(wall,6),round(json.loads(Path('archive/'+tag+'.json').read_text())['loop_s'],6)])
            f.flush()
