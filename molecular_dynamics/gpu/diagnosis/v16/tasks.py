"""Paired trials on the original V14 plugin and experimental V16 variants."""
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
ARCH=ROOT/'results'
sys.path.insert(1,str(ROOT/'v14'))
import runmesh
import bench14

SEEDS=tuple(range(101,1213,101))
MODES=dict(V14=None,linear=(0,6,5,6,0,64),wide=(0,6,5,6,0,256))
for name,shape,block in [('small',(6,5,6),160),('medium',(7,8,6),256),('large',(7,8,9),256)]:
    MODES[name+'Sort']=(1,*shape,0,block)
    MODES[name]=(2,*shape,0,block)
    MODES[name+'Halo']=(2,*shape,1,block)
    MODES[name+'Skip']=(3,*shape,1,block)
FIRST=list(MODES)
MODES.update(sparse=(4,7,8,9,0,64),sparse256=(4,7,8,9,0,256),
             sparseSort=(5,7,8,9,0,256),sign=(7,7,8,9,0,256),dense=(8,7,8,9,0,256))
for name,shape,block in [('brick',(6,10,9),224),('long',(6,5,18),224),('slab',(3,5,36),224),
                         ('cube',(7,10,9),256),('rod',(7,4,18),192),('even',(6,8,6),192)]:
    MODES[name]=(6,*shape,0,block)
    MODES[name+'Sign']=(7,*shape,0,block)
SECOND=['V14','large']+list(MODES)[len(FIRST):]
original_config=runmesh.config
original_verify=runmesh.verify

def layout(arm):
    assert MODES[arm][-1]<=256
    return ",".join(map(str,MODES[arm]))

def config(arm,probe=False):
    e=original_config('tickfive',probe)
    for k in list(e):
        if k.startswith(('V15_', 'V16_')):
            e.pop(k)
    e['VARIANT']=arm
    if MODES[arm]:
        e['V16_LAYOUT']=layout(arm)
        e['OPENMM_PLUGIN_DIR']=str(Path(e['OPENMM_PLUGIN_DIR']).with_name('tileplugin' if arm in FIRST else 'flexplugin'))
    return e

def verify(log,arm,dump=False):
    original_verify(log,'tickfive')
    lines=[l for l in log.read_text().splitlines() if l.startswith('V16 ')]
    assert lines==([f'V16 {layout(arm)} {int(dump)}'] if MODES[arm] else []), lines

runmesh.config=config
runmesh.verify=verify
launch=runmesh.launch

def control(seed,src):
    if seed<=808:
        return ARCH/f'v14/ns_{seed}_tickfive_tickfive_{seed}.csv'
    if seed>1010:
        return src/f'ns_{seed}_V14_V14_{seed}.csv'
    return ARCH/f'v15/ns_{seed}_V14_V14_{seed}.csv'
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
    arms=arms or FIRST
    if stage=='test':
        test(arms)
    elif stage=='trace':
        bench14.device(arms)
    elif stage=='second':
        bench14.measure(stage,SECOND,2,2000,105119)
    elif stage=='pilot':
        bench14.measure(stage,FIRST,2,2000,101351)
    elif stage=='long':
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(simulate,[(arm,s) for s in SEEDS for arm in arms if arm!='V14' or s>1010]))
    else:
        raise ValueError(stage)
