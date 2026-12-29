"""Fresh-process screens, paired confirmations and separate device events."""
import csv
import json
from pathlib import Path
import random
import subprocess
import sys

from runmesh import launch, trials
from model import PILOT,FAST


def measure(stage,arms,n,steps,seed):
    assert n%2==0
    root=Path(stage)
    root.mkdir()
    rng=random.Random(seed)
    with open(stage+'.csv','x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('round order arm seed steps wall_s loop_s init_s'.split())
        for i in range(-1,n):
            if i==-1:
                order=arms
                if stage=='pilot':
                    continue
            elif i%2==0:
                order=rng.sample(arms,len(arms))
            else:
                order=order[::-1]
            for j,arm in enumerate(order):
                tag=str(root/f'r{i}_{arm}')
                duration=250 if i<0 else steps
                key=seed+101*i
                wall=launch(arm,tag,key,duration)
                meta=json.loads(Path(tag+'.json').read_text())
                assert meta['variant']==arm and meta['seed']==key
                w.writerow([i,j,arm,key,duration,wall,meta['loop_s'],meta['init_s']])
                f.flush()
                print(i,arm,round(wall,5),round(meta['loop_s'],5),flush=True)


def device(arms):
    for arm in arms:
        for mode in ('events','flags'):
            launch(arm,mode+'_'+arm,101,1000,mode=mode)
    s=(trials.SRC/'profile.py').read_text().replace("width=2 if 'narrow' in v else 4","width=2")
    Path('profile.py').write_text(s)
    subprocess.run([sys.executable,'profile.py'],check=True)


if __name__=='__main__':
    stage,*arms=sys.argv[1:]
    if stage=='pilot':
        measure(stage,PILOT,2,1500,60311)
    elif stage=='second':
        measure(stage,['V13','both','split','direct','both5_48_40_36',*FAST],2,2000,61833)
    elif stage=='trace':
        device(arms)
    elif stage=='confirm':
        measure(stage,arms,12,5000,63071)
    elif stage=='extend':
        measure(stage,arms,8,10000,66023)
    else:
        raise ValueError(stage)
