"""Offline verification of the GPU packing experiment. Requires NumPy and C++17."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import zipfile
import numpy as np
from ledger import write_ledger

here=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent/'results/v3'
v='wg128-narrow-dual-wide-center-motion-rank'
names=[v,v+'-splitall',v+'-split16',v+'-packed16']


def read(name,folder=base):
    with (Path(folder)/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def verify_timing(stage,steps,rounds,variants):
    data=read(stage)
    assert len(data)==rounds*len(variants)
    with zipfile.ZipFile(base/(stage+'_raw.zip')) as raw:
        assert raw.testzip() is None
        assert len(raw.namelist())==3*(rounds+1)*len(variants)
        for r in data:
            stem='r'+r['round']+'_'+r['variant']
            meta=json.loads(raw.read(stem+'.json'))
            assert meta['steps']==steps==int(r['steps']) and meta['variant']==r['variant']
            if stage in ('holdout','repeat'):
                assert meta['seed']==int(r['seed'])==303+int(r['round'])*101
            else:
                assert meta['seed']==101
            assert meta['loop_s']==float(r['loop_s']) and meta['init_s']==float(r['init_s'])
            assert float(r['wall_s'])>meta['loop_s']>0
            assert meta['props']['DeviceName']=='Apple M2 Pro' and meta['props']['Precision']=='single'
            assert meta['openmm']=='b399af4725573963b46d6c1083fdcf7a37615857'
            energies=list(csv.DictReader(raw.read(stem+'.csv').decode().splitlines()))
            assert len(energies)==1+steps//250 and all(np.isfinite(float(a['total'])) for a in energies)
    for i in range(rounds):
        group=[r['variant'] for r in data if int(r['round'])==i]
        assert sorted(group)==sorted(variants)
        if i%2:assert group==previous[::-1]
        previous=group
    for key in ['wall_s','loop_s']:
        values={name:np.array([float(r[key]) for r in data if r['variant']==name]) for name in variants}
        for control in [v,v+'-splitall']:
            if control not in values:continue
            for candidate in variants[1:]:
                if candidate==control:continue
                delta=100*(1-values[candidate]/values[control])
                print(stage,key,control.split('-')[-1],candidate.split('-')[-1],
                      'median_s',round(np.median(values[candidate]),6),'saving_pct',
                      round(np.median(delta),5),'wins',int((delta>0).sum()),'range',delta.min(),delta.max())


def check_packing():
    # Three 10-bit counts, no carry between fields, flush above 224.
    ones=1+(1<<10)+(1<<20)
    for n in range(257):
        for shift in (0,10,20):
            assert bool(((n<<shift)+31*ones)&(256*ones))==(n>224)
    for limit in (16,32):
        used=set()
        for t in range(limit):
            columns=[((i^t)&16)+((i+t)&15) for i in range(32)]
            assert len(set(columns))==32
            used.update(enumerate(columns))
        assert used=={(i,j) for i in range(32) for j in range(32) if limit==32 or i//16==j//16}


def verify_cuts():
    from collections import defaultdict
    by_window=defaultdict(dict)
    for row in read('cuts'):
        r={k:int(val) for k,val in row.items()}
        block=by_window[r['seed'],r['start']]
        x=r['x']
        assert 0<=x<278 and x not in block
        block[x]=r
        k=0
        for name,prefix in [('fixed',''),('cyclic','cyclic_'),('chosen','chosen_')]:
            p=r['empty']
            l,h=r[prefix+'left'],r[prefix+'right']
            assert min(l,h,p)>=0 and l+h+p<=32*r['tiles']
            n=r[name+'_pairs']
            assert k<=n<=r['tiles']
            need=lambda i:max(0,16*i-l)+max(0,16*i-h)
            assert need(n)<=p<need(n+1)
            k=n
        assert 0<=r['axis']<=3 and 0<=r['shift']<16 and r['chosen_mask'].bit_count()==16
        if not r['axis']:
            assert r['chosen_mask']==65535<<r['shift'] and r['chosen_pairs']==r['cyclic_pairs']
    windows=read('windows',here.parent/'results/v1')
    assert len(windows)==len(by_window)==38
    totals=Counter()
    for w in windows:
        rows=by_window[int(w['seed']),int(w['start'])].values()
        assert sum(r['tiles'] for r in rows)==int(w['tiles'])
        assert sum(r['candidates'] for r in rows)==int(w['bound_hits'])
        for r in rows:
            assert r['steps']==int(w['steps'])
            for key in ('tiles','fixed_pairs','cyclic_pairs','chosen_pairs'):
                totals[key]+=r['steps']*r[key]
    for key in ('fixed_pairs','cyclic_pairs','chosen_pairs'):
        print(key,totals[key],totals['tiles'],'rounds',32-16*totals[key]/totals['tiles'])

    # Recompute every cut of the first window from archived coordinates, without
    # bit intervals. These calculations use only the positions at list creation.
    with np.load(here.parent/'results/v1/window.npz') as a:
        X,Y,box=a['X'],a['Y'],a['box']
        xyz=np.full((278*32,3),np.nan)
        xyz[:8867]=a['xyz'][0]
    for x,r in by_window[101,0].items():
        rows=xyz[x*32:x*32+32]
        delta=xyz[Y[X==x].ravel(),None,:]-rows
        delta-=np.rint(delta/box)*box
        mask=np.square(delta).sum(axis=2)<=1.14**2
        assert mask.sum()==r['candidates']
        p=(~mask.any(axis=1)).sum()
        assert p==r['empty']
        pos=rows-rows[0]
        pos-=np.rint(pos/box)*box
        options=[np.arange(s,s+16) for s in range(16)]
        options.extend(np.argsort(pos,axis=0,kind='stable')[:16].T)
        scores=[]
        for ids in options:
            left=np.zeros(32,bool)
            left[ids]=True
            l=mask.shape[0]-mask[:,~left].any(axis=1).sum()-p
            h=mask.shape[0]-mask[:,left].any(axis=1).sum()-p
            scores.append(min((l+p)//16,(h+p)//16,(l+h+p)//32))
        best=np.argmax(scores)
        assert scores[0]==r['fixed_pairs'] and max(scores)==r['chosen_pairs']
        assert np.argmax(scores[:16])==r['shift'] and max(scores[:16])==r['cyclic_pairs']
        assert r['axis']==max(0,best-15)
        assert r['chosen_mask']==sum(1<<int(i) for i in options[best])


def verify_levels():
    import io
    import os
    data=read('levels')
    windows=read('windows',here.parent/'results/v1')
    assert len(data)==8*len(windows)==304
    for w in windows:
        rows=[r for r in data if (r['seed'],r['start'])==(w['seed'],w['start'])]
        assert len(rows)==8
        for shifted in ('0','1'):
            subset=[r for r in rows if r['shifted']==shifted]
            assert [int(r['bits']) for r in subset]==[1,2,3,4]
            prev=int(w['bound_hits'])
            for r in subset:
                assert all(r[a]==w[b] for a,b in [('steps','steps'),('outer','bound_hits'),
                          ('truth_union','union_hits'),('hit_sum','step_hits_sum')])
                assert r['misses']=='0'
                n=int(r['active_union'])
                assert int(w['union_hits'])<=n<=prev
                assert int(w['union_ordered'])<=int(r['ordered_union'])<=int(w['bound_ordered'])
                assert int(r['hit_sum'])<=int(r['candidate_sum'])<=n*int(w['steps'])
                slots=int(r['slots'])
                assert 0<=int(r['visits'])<=slots<=2*int(r['outer'])
                assert 0<=n-(int(r['outer'])-slots//2)<=int(r['visits'])
                assert int(r['bytes'])==4*(8867*((1<<int(r['bits']))-1)+1+slots)+128*int(w['tiles'])+8867
                prev=n
    for bits in '1234':
        rows=[r for r in data if r['bits']==bits and r['shifted']=='1']
        def total(k,weighted=False):
            return sum(int(r[k])*(int(r['steps']) if weighted else 1) for r in rows)
        removed=total('outer',True)-total('active_union',True)
        print(bits,'bits, per step, weighted union, excess saved %, visits/step, bytes/list',
              total('candidate_sum')/247,total('active_union',True)/247,
              100*removed/(total('outer',True)-total('truth_union',True)),total('visits')/247,total('bytes')/38)
    with np.load(here.parent/'results/v2/motion.npz') as a:
        buf=np.array([a['seed'].item(),a['step'][0],len(a['step']),len(a['X'])],'<i4').tobytes()
        buf+=b''.join(a[k].tobytes() for k in ('box','X','Y','velm','posq'))
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'levels'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',here/'levels.cpp','-o',exe],check=True)
        sample=subprocess.check_output([exe,'--sample'],input=buf)
        assert list(csv.DictReader(io.StringIO(sample.decode())))==[
            r for r in data if r['seed']=='101' and r['start']=='6']


def verify_outputs():
    manifest={}
    for line in (base/'SHA256SUMS').read_text().splitlines():
        digest,filename=line.split('  ')
        assert filename not in manifest
        manifest[filename]=digest
        assert hashlib.sha256((base/filename).read_bytes()).hexdigest()==digest,filename
    assert set(manifest)=={p.name for p in base.iterdir() if p.name!='SHA256SUMS'}
    with zipfile.ZipFile(base/'source.zip') as z:
        assert z.testzip() is None
        assert {'src/halves.py','src/halves.cl','diagnosis/src/run_halves.sh'}<=set(z.namelist())
    with tempfile.TemporaryDirectory() as d:
        write_ledger(base,Path(d))
        for table in ('failures','timings'):
            assert read(table,d)==read(table)
        for p in base.glob('*'):
            if p.name.startswith(('events_','flags_')) or p.name=='system.json':
                (Path(d)/p.name).symlink_to(p)
        subprocess.run([sys.executable,here.parents[1]/'src/profile.py'],cwd=d,check=True)
        for k in ('module','kernel','memory','arrays','clocks'):
            assert read(k,d)==read(k)
    for name in names:
        events=[r for r in read('clocks') if r['variant']==name]
        assert len(events)==1 and events[0]['n']=='1000'
        sums=[r for r in read('module') if r['variant']==name and r['module'] in ('direct','neighbor')]
        assert len(sums)==2
        print(name,'direct+neighbor us',sum(float(r['us_step']) for r in sums))
    controls=read('force_pairs')
    assert len(controls)==42
    for mode in ('split16','packed16'):
        rows=[r for r in controls if r['mode']==mode]
        assert [int(r['ps']) for r in rows]==list(range(0,1001,50))
        assert all(r['force_sha256']==r['control_sha256'] and float(r['max_delta_kJ_mol_nm'])==0 for r in rows)
        print(mode,'max dE vs full',max(abs(float(r['energy_kJ_mol'])-float(r['control_energy_kJ_mol'])) for r in rows))
    for name in names:
        rows=[r for r in read('audit') if r['variant']==name]
        assert len(rows)==21
        assert all(0<=float(r['ref_l2'])<1e-5 and abs(float(r['ref_dE']))<0.1 for r in rows)
        print(name,'max Reference L2, abs dE',max(float(r['ref_l2']) for r in rows),max(abs(float(r['ref_dE'])) for r in rows))
    tiles=read('tiles')
    assert Counter(r['variant'] for r in tiles)==Counter({k:6 for k in names})
    assert all(r['missed']==r['duplicate']==r['duplicate_slots']=='0' for r in tiles)
    records=read('equivalence')
    coverage=read('halves_coverage')
    assert len(coverage)==258 and len(records)==774
    frames={(r['seed'],r['frame']):r for r in coverage}
    used=total=paired=0
    for seed in ('101','202'):
        for i in range(129):
            r=frames[seed,str(i)]
            assert r['missing']==r['duplicate']==r['skipped_hits']=='0'
            assert int(r['ordinary_hits'])+int(r['excluded_tile_hits'])==int(r['all_hits'])
            assert int(r['step'])==max(0,i-1)
            a,b,c=map(int,[r['tiles'],r['paired_tiles'],r['rounds']])
            assert 0<=b<=a and c==32*a-16*b
            subset=[u for u in records if u['seed']==seed and u['frame']==str(i)]
            assert {u['mode'] for u in subset}=={'split16','packed16','splitall'}
            assert len({(u['state_sha256'],u['list_sha256']) for u in subset})==1
            assert all(u['paired']==r['paired_tiles'] and u['tiles']==r['tiles'] for u in subset)
            if i!=1:
                used+=c
                total+=a
                paired+=b
    print('256 distinct time samples, paired tiles, total, mean rounds, savings %',paired,total,used/total,50*paired/total)


if __name__=='__main__':
    check_packing()
    verify_cuts()
    verify_levels()
    verify_timing('halves',5000,8,names)
    for stage in ('holdout','repeat'):
        verify_timing(stage,5000,8,[v,v+'-packed16'])
    if (base/'trial.csv').exists():
        verify_timing('trial',1000,2,names[:3])
        verify_timing('check',1000,2,names)
    verify_outputs()
    print('Halves checks passed')
