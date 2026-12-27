"""Two live prefixes and independent snapshots. No timings."""
import sys,os,subprocess
from pathlib import Path
import numpy as np
gpu=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(gpu/'src'))
from bench import env
v=os.getenv('SAMPLE_VARIANT','wg128-narrow-dual-wide-center')
if len(sys.argv)==1 or len(sys.argv)==2:
    for seed in (101,202):
        for mode in (('windows',) if len(sys.argv)>1 else ('live','snap','sorted','windows')):
            e=env(v)
            e.pop('REPLAY',None)
            if mode!='live':e['REPLAY']='1'
            out=Path('diagnosis')/f'{mode}_{seed}'
            out.mkdir()
            e.update(OPENMM_PLUGIN_DIR=str(Path('diagnosis').resolve()),DUMP=str(out))
            subprocess.run([sys.executable,__file__,mode,str(seed)],env=e,check=True)
            print(out,len(list(out.glob('*.bin'))),flush=True)
else:
    from run import context,u
    mode,seed=sys.argv[1:]
    if mode=='sorted':
        source=(gpu/'src/run.py').read_text().split('def main():')[0]
        init='    ctx.setPositions(g.positions)\n    ctx.applyConstraints(1e-6)'
        assert source.count(init)==1
        ns={}
        exec(source.replace(init,'    ctx.setPositions(initial)'),ns)
    else:
        ctx,integ,_=context()
    if mode=='windows':
        ctx.setVelocitiesToTemperature(300*u.kelvin,int(seed))
        ctx.applyVelocityConstraints(1e-6)
        integ.step(128)
    elif mode!='live':
        for x in np.load(gpu/f'results/v1/ns_{v}_{seed}.frames.npz')['x']:
            if mode=='sorted':
                ns['initial']=x
                ctx,integ,_=ns['context']()
            else:
                ctx.setPositions(x)
            ctx.getState(forces=True)
            if mode=="sorted": del ctx,integ
    else:
        ctx.setVelocitiesToTemperature(300*u.kelvin,int(seed))
        ctx.applyVelocityConstraints(1e-6)
        ctx.getState(energy=True)
        for _ in range(4):
            integ.step(250)
            ctx.getState(energy=True)
