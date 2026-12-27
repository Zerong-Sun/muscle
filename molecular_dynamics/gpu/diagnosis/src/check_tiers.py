"""Verify the V4 archive without OpenMM. Requires NumPy 2 and C++17."""
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

from test_deltas import replay
from tier_tables import baseline,test,stages,read,summarize

here=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent/'results/v4'

def check_manifest():
    names=set()
    for row in (base/'SHA256SUMS').read_text().splitlines():
        digest,name=row.split('  ')
        assert name not in names and Path(name).name==name
        assert hashlib.sha256((base/name).read_bytes()).hexdigest()==digest,name
        names.add(name)
    assert names=={p.name for p in base.iterdir()}-{'SHA256SUMS'}
    with zipfile.ZipFile(base/'source.zip') as z:
        assert z.testzip() is None
        assert {'src/tiers.cl','src/tiers.py','diagnosis/src/deltas.cpp','diagnosis/src/decode.cl',
                'diagnosis/src/run_tiers.sh','diagnosis/src/check_tiers.py'}<=set(z.namelist())
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        summarize(base,tmp)
        for name in ('timings','pairs','storage','maintenance','encoding','work'):
            assert read(base,name)==read(tmp,name)
        for p in base.iterdir():
            if p.name.startswith(('flags_','events_')) or p.name=='system.json':
                (tmp/p.name).symlink_to(p)
        subprocess.run([sys.executable,here.parents[1]/'src/profile.py'],cwd=tmp,check=True)
        for name in ('kernel','module','clocks','arrays','memory'):
            assert read(base,name)==read(tmp,name)

def check_timings():
    for stage,(rounds,steps,variants) in stages.items():
        rows=read(base,stage)
        if stage=='radius':
            orders={tuple(r['variant'] for r in rows if r['round']==str(i)) for i in range(rounds)}
            assert len(orders)==6
        with zipfile.ZipFile(base/(stage+'_raw.zip')) as logs:
            assert logs.testzip() is None and len(logs.namelist())==3*(rounds+1)*len(variants)
            for i in range(-1,rounds):
                for name in variants:
                    stem=f'r{i}_{name}'
                    m=json.loads(logs.read(stem+'.json'))
                    n=steps if i>=0 else 250
                    seed=101 if stage in ('pilot','fusion') else 303+101*max(i,0)
                    if stage=='radius':seed=1111+101*max(i,0)
                    assert m['seed']==seed and m['steps']==n and m['variant']==name
                    assert m['props']['DeviceName']=='Apple M2 Pro' and m['props']['Precision']=='single'
                    assert m['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
                    energy=list(csv.DictReader(logs.read(stem+'.csv').decode().splitlines()))
                    assert [int(r['step']) for r in energy]==list(range(0,n+1,250))
                    assert all(math.isfinite(float(r['total'])) for r in energy)
                    if i<0:continue
                    r=next(x for x in rows if x['variant']==name and int(x['round'])==i)
                    assert int(r.get('seed',101))==seed
                    assert float(r['wall_s'])>m['loop_s']==float(r['loop_s'])>0
                    assert m['init_s']==float(r['init_s'])
    for r in read(base,'timings'):
        print(r['stage'],r['test'].split('-')[-1],r['metric'],
              'median saving %',round(float(r['median_saving_pct']),3),r['wins'],'/',r['pairs'])

def check_codec():
    ref={(r['seed'],r['start'],r['bits']):r for r in read(here.parent/'results/v3','levels')
         if r['shifted']=='1' and r['bits'] in ('2','4')}
    data=read(base,'deltas')
    assert len(data)==152 and len(ref)==76
    for split in ('0','1'):
        rows=[r for r in data if r['split']==split]
        assert {(r['seed'],r['start'],r['bits']) for r in rows}==set(ref)
        for row in rows:
            w=ref[row['seed'],row['start'],row['bits']]
            assert w['steps']==row['steps'] and w['slots']==row['verified'] and w['bytes']==row['raw_B']
            assert int(row['verified'])==sum(int(row[k]) for k in ('unit','small','large'))
            assert int(row['coded_B'])==sum(int(row[k]) for k in ('payload_B','offset_B','fixed_B'))
            assert int(row['offset_B'])==4*(8867*((1<<int(row['bits']))-1)*(1+int(split))+1)
    local=read(base,'local')
    assert len(local)==76 and {(r['seed'],r['start'],r['bits']) for r in local}==set(ref)
    for row in local:
        w=ref[row['seed'],row['start'],row['bits']]
        assert w['steps']==row['steps'] and w['slots']==row['verified'] and w['bytes']==row['raw_B']
        assert int(row['verified'])==sum(int(row[k]) for k in ('unit','small','large'))
        assert int(row['coded_B'])==1112+sum(int(row[k]) for k in ('payload_B','offset_B','fixed_B'))
        assert row['split']=='1' and int(row['offset_B'])==4*(8867*((1<<int(row['bits']))-1)*2+1)
    replay(base)
    build=read(base,'encode')
    assert len(build)==54
    data=read(base,'decode')
    assert len(data)==252
    num,den=json.loads((base/'system.json').read_text())['timebase']
    for bits in ('2','4'):
        w=ref['101','6',bits]
        refrow=next(r for r in local if r['seed']=='101' and r['start']=='6' and r['bits']==bits)
        for i in range(-1,8):
            rows=[r for r in build if int(r['round'])==i and r['bits']==bits]
            assert [r['stage'] for r in rows]==['lengths','groupOffsets','emitCodes']
            for row in rows:
                assert int(row['bins'])==2*8867*((1<<int(bits))-1)
                assert row['payload_B']==refrow['payload_B'] and row['slots']==w['slots']
                assert math.isclose(int(row['ticks'])*num/den/1000,float(row['us']),rel_tol=1e-5)
        for mode in ('raw','coded'):
            for i in range(-1,8):
                group=[r for r in data if r['bits']==bits and r['method']==mode and int(r['round'])==i]
                assert [int(r['step']) for r in group]==list(range(6,13))
                assert sum(int(r['visits']) for r in group)==int(w['visits'])
                assert sum(int(r['active']) for r in group)==int(w['candidate_sum'])
                assert group[-1]['active']==w['active_union']
                for r in group:
                    assert r['different_words']==('0' if i<0 or r['step']=='12' else '-1')
                    assert int(r['order'])==(i+(mode=='coded'))%2
                    assert math.isclose(int(r['ticks'])*num/den/1000,float(r['us']),rel_tol=1e-5)
    for r in read(base,'storage'):print('size',r['bits'],r['split'],r['coded_B'])
    for r in read(base,'encoding'):print('encode',r['bits'],r['median_us_list'])
    for r in read(base,'maintenance'):print('decode',r['bits'],r['method'],r['median_us_step'])

def check_tiles():
    # Last batch may have one mixed and one pure delayed tile. The mixed
    # tile must be early. Both partial queues retain all their valid entries.
    for a in range(257):
        for b in range(257):
            counts=a+(b<<16)
            assert bool((counts+31*65537)&(256*65537))==(max(a,b)>224)
            fa,ra=divmod(a,32)
            fb,rb=divmod(b,32)
            assert fa+fb+(ra+rb+31)//32==(a+b+31)//32
            for i in range((ra+rb+31)//32):
                tail=([False]*ra+[True]*rb)[32*i:32*i+32]
                assert tail and (32*i>=ra)==all(tail)
    inspected=read(base,'tiles')
    variants=set(stages['pilot'][2]+stages['fusion'][2]+[test+'all'])
    assert Counter(r['variant'] for r in inspected)==Counter({k:6 for k in variants})
    assert all(r['missed']==r['duplicate']==r['duplicate_slots']=='0' for r in inspected)
    for name in (baseline,test,test+'all'):
        rows=[r for r in read(base,'audit') if r['variant']==name]
        assert len(rows)==21
        worst=max(float(r['ref_l2']) for r in rows)
        energy=max(abs(float(r['ref_dE'])) for r in rows)
        print(name,'vs Reference',worst,energy)
        assert worst<1e-5 and energy<.1
    fp=read(base,'force_pairs')
    assert [int(r['ps']) for r in fp]==list(range(0,1001,50))
    assert all(r['force_sha256']==r['control_sha256'] and float(r['max_delta_kJ_mol_nm'])==0 for r in fp)
    print('same layout dE',max(abs(float(r['energy_kJ_mol'])-float(r['control_energy_kJ_mol'])) for r in fp))
    medium=read(base,'medium_coverage')
    assert len(medium)==258
    assert {(r['seed'],int(r['frame'])) for r in medium}=={(s,i) for s in ('101','202') for i in range(129)}
    for r in medium:
        assert int(r['step'])==max(0,int(r['frame'])-1)
        assert r['missing']==r['duplicate']==r['skipped_hits']=='0'
        assert int(r['ordinary_hits'])+int(r['excluded_tile_hits'])==int(r['all_hits'])
        assert 0<=int(r['late_tiles'])<=int(r['tiles'])
        assert int(r['skipped_tiles'])==(1-int(r['expanded']))*int(r['late_tiles'])
        assert r['expanded']=='1' or r['late_hits']=='0'
    identity=read(base,'identity')
    coverage=read(base,'tier_coverage')
    frames={(r['seed'],int(r['frame'])):r for r in coverage}
    assert len(identity)==516 and len(frames)==len(coverage)==258
    total=Counter()
    for seed in ('101','202'):
        for i in range(129):
            r=frames[seed,i]
            assert int(r['step'])==max(0,i-1)
            assert r['missing']==r['duplicate']==r['skipped_hits']=='0'
            assert int(r['ordinary_hits'])+int(r['excluded_tile_hits'])==int(r['all_hits'])
            assert 0<=int(r['late_tiles'])<=int(r['tiles'])
            assert int(r['skipped_tiles'])==(1-int(r['expanded']))*int(r['late_tiles'])
            assert r['expanded']=='1' or r['late_hits']=='0'
            rows=[row for row in identity if row['seed']==seed and int(row['frame'])==i]
            a,b=rows
            assert {a['mode'],b['mode']}=={'tier','tierall'}
            assert all(a[k]==b[k] for k in a if k!='mode')
            assert a['late']==r['late_tiles'] and a['fresh']==r['rebuild']
            assert all(a[k]==r[k] for k in ('step','expanded','tiles'))
            if int(a['fresh']):assert a['expanded']=='0'
            else:
                assert i>0 and previous['list_sha256']==a['list_sha256']
                assert int(previous['expanded'])<=int(a['expanded'])
            previous=a
            if i!=1:
                for k in ('rebuild','expanded','late_tiles','skipped_tiles','tiles','ordinary_hits','late_hits'):
                    total[k]+=int(r[k])
    assert total['late_hits']>0 and total['skipped_tiles']>0
    print('256 time points',total,'skipped %',100*total['skipped_tiles']/total['tiles'])

if __name__=='__main__':
    check_manifest()
    check_timings()
    check_codec()
    check_tiles()
    print('Tier checks passed')
