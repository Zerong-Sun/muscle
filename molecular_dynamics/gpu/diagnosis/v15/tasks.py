"""Use the V14 harness and plugin for the control, preserving its build and inputs."""
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
ARCH=ROOT/'results'
sys.path.insert(1,str(ROOT/'v14'))
import runmesh
import bench14

SEEDS=tuple(range(101,1011,101))
MODES=dict(V14=0,cell=1,cubic=2,full=3,lanes=4,prep=5,one=6)
FIRST=list(MODES)
MODES.update(plain=7,flat=8,wide=9,large=10,prep25=11,flat25=12,preflat=13,trans=14,plain128=15)
SECOND=['V14']+list(MODES)[len(FIRST):]
MODES.update(base128=16,cell128=17,cubic128=18,base256=19,cubic256=20,tile=21,shared=22)
THIRD=['V14']+[k for k in MODES if MODES[k]>=16]
original_config=runmesh.config
original_verify=runmesh.verify

def config(arm,probe=False):
    e=original_config('tickfive',probe)
    e.pop('V15_MODE',None)
    e['VARIANT']=arm
    if MODES[arm]:
        e['V15_MODE']=str(MODES[arm])
        e['OPENMM_PLUGIN_DIR']=str(Path(e['OPENMM_PLUGIN_DIR']).with_name('sharedplugin' if MODES[arm]<=6 else 'tunedplugin' if MODES[arm]<=15 else 'groupplugin'))
    return e

def verify(log,arm):
    original_verify(log,'tickfive')
    lines=[l for l in log.read_text().splitlines() if l.startswith('V15 ')]
    assert lines==(['V15 '+str(MODES[arm])] if MODES[arm] else []), lines

runmesh.config=config
runmesh.verify=verify
launch=runmesh.launch

def control(seed,src):
    if seed<=808:
        return ARCH/f'v14/ns_{seed}_tickfive_tickfive_{seed}.csv'
    return src/f'ns_{seed}_V14_V14_{seed}.csv'

def test(arms):
    for arm in arms:
        tag='test_'+arm
        launch(arm,tag,101,5,mode='long')
        with open(tag+'_'+arm+'_101.csv') as f,control(101,ARCH).open() as g:
            a=list(csv.DictReader(f))
            b=list(csv.DictReader(g))[:11]
            matches=sum(x['xv_sha256']==y['xv_sha256'] for x,y in zip(a,b))
            assert len(a)==11 and a[0]['xv_sha256']==b[0]['xv_sha256']
            print(arm,matches,flush=True)

def simulate(job):
    arm,seed=job
    tag=f'ns_{seed}_{arm}'
    launch(arm,tag,seed,1000,mode='long')
    print(Path(tag+'.log').read_text().strip(),flush=True)

if __name__=='__main__':
    stage,*arms=sys.argv[1:]
    arms=arms or list(MODES)
    if stage=='test':
        test(arms)
    elif stage=='trace':
        bench14.device(arms)
    elif stage=='third':
        bench14.measure(stage,THIRD,4,2000,84511)
    elif stage=='second':
        bench14.measure(stage,SECOND,4,2000,77761)
    elif stage=='pilot':
        bench14.measure(stage,FIRST,4,2000,71023)
    elif stage=='long':
        jobs=[(arm,s) for s in SEEDS for arm in arms if arm!='V14' or s>808]
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(simulate,jobs))
    else:
        raise ValueError(stage)
