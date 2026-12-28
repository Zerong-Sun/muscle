"""Run from scratch directory with stock wheel in Python environment."""
from pathlib import Path
from energy import OPTIONS as ENERGY_OPTIONS
from origin import VARIANTS
import precision
OPTIONS = dict(ENERGY_OPTIONS)
OPTIONS.update({k: {**OPTIONS['compact'],**v} for k,v in {**VARIANTS,**precision.OPTIONS}.items()})
from joint import MODES
joint_modes=(*MODES,"fp7")
import sys,subprocess,time,json,os,csv,random,re,statistics
src=Path(__file__).resolve().parent
modes={'stock':{},'rebuild':{},'ratio':dict(EW='ratio'),'dual':dict(EW='dual'),'early':dict(EARLY='1'),
       'packed16':dict(HALVES='fast'),'split16':dict(HALVES='skip'),'splitall':dict(HALVES='full'),
       'motion':dict(MOTION='1'),'rank':dict(LOCAL_RANK='1'),
       'box':dict(BOX='1'),'narrow':dict(NARROW='1'),'residual':dict(RESIDUAL='1'),
       'wg64':dict(WG='64'),'wg32':dict(WG='32'),'wg128':dict(WG='128'),'pack':dict(PACK='1'),'unroll':dict(UNROLL='1'),
       'thin':dict(SKIN='0.06'),'wide':dict(SKIN='0.14'),'center':dict(CENTER='1'),'mid':dict(SKIN='0.08')}
tier_modes={'tier','tierall','tierlong','tiershort','tierfuse','tierfuseall','tierfusel','tierfuselall'}
modes.update({name:dict(TIER=name[4:] or 'base') for name in tier_modes})
modes['tierall']['TIER']='full'
half_modes=tier_modes|{'split16','splitall','packed16'}

round_modes={'roundmark': 'mark', 'roundfar': 'far', 'roundgroup': 'group'}
split_modes={'far8','far8mask','far8wide'}

def env(v,probe=False):
    parts=v.split('-')
    overrides={}
    if parts[-1] in OPTIONS:
        overrides=OPTIONS[parts.pop()]
        if parts[-1:]!=['fp7']:
            raise ValueError('Drift probes require V9')
    if set(joint_modes).intersection(parts):
        if parts[:-1]!=['wg128','narrow','dual','wide','center','motion','rank'] or parts[-1] not in joint_modes:
            raise ValueError('Joint Ewald requires a single option after V2')
    if round_modes.keys() & set(parts):
        if parts[:-1]!=['wg128','narrow','dual','wide','center','motion','rank'] or parts[-1] not in round_modes:
            raise ValueError('Round masks require a single option after V2')
    if split_modes.intersection(parts):
        if parts[:7]!=['wg128','narrow','dual','wide','center','motion','rank'] or parts[7] not in split_modes or parts[8:] not in ([],['early']):
            raise ValueError('Split Ewald requires the V2 Villin baseline')
    selected=[m for m in parts if m in half_modes]
    if selected and (len(selected)!=1 or parts[:-1]!=['wg128','narrow','dual','wide','center','motion','rank']
                     or parts[-1]!=selected[0]):
        raise ValueError('Use a single list experiment after wg128-narrow-dual-wide-center-motion-rank')
    e=os.environ.copy()
    for key in {'OPENMM_PLUGIN_DIR','FLAGS','TILES','VARIANT','PROFILE_HEADER','ROUND_MASK','MD_UPLOAD','MD_REPORT'}|set().union(*modes.values(),*OPTIONS.values()):
        e.pop(key,None)
    if v!='stock':
        e['OPENMM_PLUGIN_DIR']=str(Path('probe/plugin' if probe else 'plugin').resolve())
        for m in parts:
            if m in round_modes:
                e.update(EW='far8wide', ROUND_MASK=round_modes[m])
            else:
                e.update({'EW':m} if m in split_modes or m in joint_modes else modes[m])
    for key,value in overrides.items():
        if value is None:
            e.pop(key,None)
        else:
            e[key]=value
    e['VARIANT']=v
    return e

def run(v,label,n,seed=101,probe=False,flags=False):
    e=env(v,probe)
    if probe or flags:e['TILES']='1'
    if flags:e['FLAGS']='1'
    cmd=['/usr/bin/time','-l',sys.executable,str(src/'run.py'),label,str(seed),str(n),'250']
    with open(label+'.log','w') as log:
        start=time.perf_counter()
        subprocess.run(cmd,env=e,stdout=log,stderr=log,check=True)
        wall=time.perf_counter()-start
    data=json.loads(Path(label+'.json').read_text())
    rss=int(re.search(r'(\d+)\s+maximum resident set size',Path(label+'.log').read_text())[1])
    return [wall,data['loop_s'],data['init_s'],rss/2**20]

def main():
    stage=sys.argv[1]
    if stage=='long':
        for v in sys.argv[2:]:
            name,seed=v.split(':')
            print(name,run(name,f'ns_{name}_{seed}',500000,int(seed)),flush=True)
    elif stage in ['events','flags']:
        for v in sys.argv[2:]:
            print(v,run(v,stage+'_'+v,1000,probe=stage=='events',flags=stage=='flags'),flush=True)
    else:
        n,reps=map(int,sys.argv[2:4])
        variants=sys.argv[4:] or [m for m in modes if m not in half_modes]
        rng=random.Random(34022)
        rows={v:[] for v in variants}
        Path(stage).mkdir(exist_ok=True)
        with open(stage+'.csv','w') as f:
            w=csv.writer(f)
            w.writerow(['round','order','variant','steps','wall_s','loop_s','init_s','rss_MiB'])
            for i in range(-1,reps):
                order=variants.copy() if i==-1 else order[::-1]
                if i%2==0:rng.shuffle(order)
                for j,v in enumerate(order):
                    result=run(v,f'{stage}/r{i}_{v}',250 if i<0 else n)
                    if i>=0:
                        rows[v].append(result)
                        w.writerow([i,j,v,n,*result])
                        f.flush()
                print('round',i,flush=True)
                if i>=0:
                    for v in sorted(rows,key=lambda v:statistics.median(x[1] for x in rows[v])):
                        print(v,*[round(statistics.median(c),5) for c in zip(*rows[v])],flush=True)
if __name__=='__main__':main()
