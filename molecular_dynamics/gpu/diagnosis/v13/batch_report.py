"""Offline checks for fixed-work batches. Raw arrays retained for the first two serial batches."""
from pathlib import Path
from statistics import median
import io
import json
import zipfile
import numpy as np
from batch import digest, MODES, ROUNDS, STEPS, TASKS, order, quality, FORCE_LIMIT, ENERGY_LIMIT
from report import write


def fingerprint(data):
    return dict(fields={k:digest({k:v}) for k,v in data.items()},U=data['U'].tolist(),K=data['K'].tolist())


def pack_batch(dest):
    with zipfile.ZipFile(dest/'batch.zip','x',zipfile.ZIP_DEFLATED) as z:
        z.write('batch.log')
        for p in sorted(Path('batch').glob('**/*')):
            if not p.is_file():
                continue
            if p.suffix=='.npz' and not p.name.endswith('.replay.npz'):
                item=json.loads(p.with_suffix('.json').read_text())
                with np.load(p) as a,np.load(p.with_suffix('.replay.npz')) as b:
                    assert quality(dict(a),dict(b),item['steps'])=={k:item[k] for k in
                        ('frames','state_sha256','replay_sha256','accepted','max_rel_F','max_abs_dU')}
                    z.writestr(str(p.with_suffix('.fields.json')),json.dumps(fingerprint(dict(a))))
            if p.suffix!='.npz' or p.parent.name in ('r0_V12_serial','r0_V13_serial'):
                z.write(p)


def summarize_batch(src,out):
    rows=[]
    metrics={name:[] for name in MODES}
    seen={}
    fields={}
    with zipfile.ZipFile(src/'batch.zip') as z:
        raw=z.read('batch/runs.jsonl').decode().splitlines()
        assert len(raw)==len(MODES)*(ROUNDS+1)
        binary=(src/'preflight.log').read_text().splitlines()[0].split()[1]
        for pos,line in enumerate(raw):
            r=json.loads(line)
            group,idx=divmod(pos,len(MODES))
            i=group-1
            name=order(i)[idx]
            arm,n,count=MODES[name]
            steps=250 if i<0 else STEPS
            assert r['round']==i and r['order']==idx and r['mode']==name and r['workers']==n
            assert r['build']==binary and r['wall_s']>0 and r['steps']==steps
            assert r['seeds']==[51001+101*(i*TASKS+j) for j in range(TASKS)]
            runs=[]
            for seed in r['seeds']:
                key=f'batch/r{i}_{name}/{seed}'
                item=json.loads(z.read(key+'.json'))
                assert item['seed']==seed and item['arm']==arm and item['steps']==steps
                props=item['props']
                assert props['DeviceName']=='Apple M2 Pro' and props['UseCpuPme']=='false'
                assert props['Precision']=='single' and item['version']=='8.6.1'
                assert 0<=item['accepted']<=item['frames']==steps//250
                assert (item['accepted']==item['frames'])==(
                    item['max_rel_F']<=FORCE_LIMIT and item['max_abs_dU']<=ENERGY_LIMIT)
                fp=json.loads(z.read(key+'.fields.json'))
                fields[seed,name]=fp
                if i==0 and name.endswith('_serial'):
                    with np.load(io.BytesIO(z.read(key+'.npz'))) as d, np.load(io.BytesIO(z.read(key+'.replay.npz'))) as q:
                        assert fp==fingerprint(dict(d))
                        measured=quality(dict(d),dict(q),steps)
                    for k,v in measured.items():
                        if isinstance(v,float):
                            np.testing.assert_allclose(v,item[k],rtol=1e-10)
                        else:
                            assert v==item[k]
                seen.setdefault((arm,seed),set()).add(item['state_sha256'])
                runs.append(item)
            elapsed=r['wall_s']
            accepted=sum(t['accepted'] for t in runs)
            frames=sum(t['frames'] for t in runs)
            size=sum(t['size'] for t in runs)
            worst_f=max(t['max_rel_F'] for t in runs)
            worst_u=max(t['max_abs_dU'] for t in runs)
            rows.append([i,idx,name,n,TASKS,steps,elapsed,frames,accepted,accepted/elapsed,size,worst_f,worst_u])
            if i>=0:
                metrics[name].append((elapsed,accepted/elapsed,worst_f,worst_u,accepted))
    write(out/'batches.csv','round order mode workers replicas steps_per_replica wall_s frames accepted accepted_per_s bytes max_rel_F max_abs_dU',rows)
    comparison=[]
    for seed,name in sorted(fields):
        if seed<51001 or not name.startswith('V13_pool'):
            continue
        a,b=fields[seed,'V13_serial'],fields[seed,name]
        match=[int(a['fields'][k]==b['fields'][k]) for k in ('step','box','x','v','force','U','K')]
        delta=[max(abs(np.array(a[k])-np.array(b[k]))) for k in ('U','K')]
        comparison.append([seed,name,*match,*delta])
    write(out/'batch_fields.csv','seed mode same_step same_box same_x same_v same_F same_U same_K max_abs_dU max_abs_dK',comparison)
    diff=sum(len(u)>1 for (arm,s),u in seen.items() if arm=='V12_split' and s>=51001)
    rows=[]
    for name,vals in metrics.items():
        wall,rate,worst_f,worst_u,accepted=map(list,zip(*vals))
        for control in ('V12_serial','V13_serial','V13_pool1'):
            ratios=[100*(w/a[0]-1) for w,a in zip(wall,metrics[control])]
            rows.append([name,control,len(vals),median(wall),median(ratios),min(ratios),max(ratios),
                         sum(v<0 for v in ratios),sum(accepted),median(rate),max(worst_f),max(worst_u),diff])
    write(out/'batch_summary.csv','mode control groups median_s paired_pct min_pct max_pct wins accepted median_accepted_per_s max_rel_F max_abs_dU V13_seeds_with_state_difference',rows)


if __name__=='__main__':
    pack_batch(Path('.'))
    summarize_batch(Path('.'),Path('.'))
