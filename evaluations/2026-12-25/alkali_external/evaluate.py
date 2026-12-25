"""Retrospective single-substitution validation on public industrial enzyme panels."""
import csv, hashlib, json, sys
from pathlib import Path
from itertools import combinations
from collections import defaultdict, Counter
from types import SimpleNamespace
from statistics import mean
import numpy as np
out=Path(__file__).resolve().parent
repo=out.parents[2]
sys.path.insert(0,str(repo/'datasets/alkaliprotein'))
import audit_condition_preferences as audit
import mac_training_baselines as base
import mac_training_embeddings as emb
root=repo/'outputs/alkali-mac-training'
cache=root/'external-replay'
v=root/'views'
ref=root/'optimization-v2'
pcl=ref/'source-review/huang2019-pcl-paired/frozen-reference-replay'
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def write(n,rows):
    with (out/(n+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
frozen,groups,*_=audit._read_inputs(root.parent)
train=list(frozen.values())
chains={r['construct_id']:json.loads(r['chains_json']) for r in read(v/'constructs.csv')}
names={r['construct_id']:r['construct_name'] for r in read(v/'constructs.csv')}
papers={'XynA':'10.3390/foods12040879','BacPelA':'10.3390/ijms24010538','PCL':'10.1016/j.ejbt.2019.04.002','BSP165':'10.1371/journal.pone.0014608'}
held=[]
for r in read(v/'observations.csv'):
    if r['study_id'] in (papers['XynA'],papers['BacPelA']) and r['task_id']==audit.TASK:
        if names[r['construct_id']] in ['XynA-NT','XynA-SN','XynA-VT']: continue
        held.append(dict(r,paper='XynA' if r['study_id']==papers['XynA'] else 'BacPelA'))
for c in read(pcl/'chains.csv'):
    chains[c['construct_id']]=[c];names[c['construct_id']]=c['construct_id']
labels={x['record_id']:x for x in read(ref/'reference-catalog/public_residual_reference.csv')}
for r in read(pcl/'cases.csv'):
    x=labels[r['case_id']]
    held.append(dict(r,paper='PCL',study_id=x['study_id'],observation_id=r['case_id'],batch_id=r['condition_id'],
                     **{k:x[k] for k in ['value','label_kind','lower','upper']}))
seq=''.join((out/'3jug.fasta').read_text().splitlines()[1:])
assert len(seq)==345 and seq[91-12]=='Q' and seq[226-12]=='E'
for name,changes in [('WT',{}),('Q91R',{91:'R'}),('E226G',{226:'G'}),('double',{91:'R',226:'G'})]:
    s=''.join(changes.get(i,a) for i,a in enumerate(seq,12))
    cid='3JUG_'+name
    chains[cid]=[dict(sequence=s,sequence_sha256=sha(s),chain_role='assayed_enzyme',copy_number='')]
    names[cid]=cid
    for r in read(out/'fig4c.csv'):
        ph=r['ph']; val=float(r[name])
        held.append(dict(construct_id=cid,observation_id=cid+'_'+ph,study_id=papers['BSP165'],paper='BSP165',batch_id='Fig4C_'+ph,
            exposure_ph=ph,exposure_temperature_c='50',exposure_duration_h='1',exposure_alkali='',denominator='same_construct_untreated',
            exposure_metadata_json=json.dumps(dict(buffer='Gly-NaOH' if float(ph)<11 else 'phosphate-NaOH',buffer_molar=.05)),
            readout_protocol_json='{}',label_kind='interval',lower=str(max(0,val-2)),upper=str(val+2)))
assert len(train)==62 and len(held)==78
assert not {x['study_id'] for x in train}&set(papers.values())
assert not set(frozen)&{x['observation_id'] for x in held}
def ids(rows):return {x['construct_id'] for x in rows}
def chain(i):
    a,=chains[i]
    assert sha(a['sequence'])==a['sequence_sha256']
    return a['sequence']
assert not {chain(i) for i in ids(train)}&{chain(i) for i in ids(held)}
def vectors():
    raw=np.load(root/'embeddings/esm2_150m.npz')
    vec=dict(zip(raw['sequence_sha256'].astype(str),raw['embeddings']))
    path=out/'external_vectors.npz'
    if not path.exists():
        import torch
        torch.set_num_threads(4)
        model,tok=emb.load_model(SimpleNamespace(model='150m',checkpoint_dir=cache/'150m',device='cpu'),torch)
        computed={}
        for i in sorted(ids(held)):
            s=chain(i)
            computed[sha(s)]=emb.extract_batch(model,tok,torch,[s],'cpu',640)[0]
        check=chain(sorted(ids(train))[0])
        delta=np.max(abs(emb.extract_batch(model,tok,torch,[check],'cpu',640)[0]-vec[sha(check)]))
        print('control max error',delta,flush=True)
        assert delta<0.001
        np.savez_compressed(path,**computed)
    vec.update(dict(np.load(path)))
    return {i:[vec[sha(chain(i))]] for i in ids(train+held)}
features=vectors()
models=['M2','M2_rbf','M3']
metrics=models+['vote','joint_error','agree','opposite']
def predict(t,h):
    return {m:vals for m,vals in base.predictions(t,h,chains,{'M3':features}) if m in models}
def test(t,h,tag):
    pred=predict(t,h)
    bybatch=defaultdict(list)
    for i,x in enumerate(h):
        bybatch[x['paper'],x['batch_id']].append(i)
    rows=[]
    for (paper,batch),ii in sorted(bybatch.items()):
        for i,j in combinations(sorted(ii,key=lambda k:h[k]['construct_id']),2):
            a,b=h[i],h[j]
            assert a['denominator']==b['denominator']=='same_construct_untreated'
            assert all(a.get(k)==b.get(k) for k in (*audit.AXES,'readout_id','exposure_id'))
            left,right=a['construct_id'],b['construct_id']
            u,w=chain(left),chain(right)
            if len(u)!=len(w):continue
            diff=[k for k,(x,y) in enumerate(zip(u,w),1) if x!=y]
            if len(diff)!=1:continue
            site=diff[0]+(11 if paper=='BSP165' else 0)
            direction=audit.direction(audit._interval(a),audit._interval(b))
            row=dict(run=tag,paper=paper,site=site,pair=left+'|'+right,batch=batch,obs_a=a['observation_id'],obs_b=b['observation_id'],direction=direction)
            votes=[]
            for m in models:
                d=float(pred[m][i]-pred[m][j])
                votes.append(0 if abs(d)<=1e-9 else (1 if d>0 else -1))
                row[m+'_gap_pp']=d
            majority=next((k for k in [-1,1] if votes.count(k)>=2),0)
            for m,k in zip(models+['vote'],votes+[majority]):
                row[m]=(1+k*direction)/2 if direction else ''
            row['joint_error']=int(votes[1]==votes[2]==-direction) if direction else ''
            row['agree']=int(votes[1]==votes[2]!=0) if direction else ''
            row['opposite']=int(votes[1]*votes[2]<0) if direction else ''
            rows.append(row)
    return rows

def group(rows,keys):
    result=defaultdict(list)
    for r in rows:result[tuple(r[k] for k in keys)].append(r)
    return result

def avg(rs):
    return {m:mean(r[m] for r in rs) for m in metrics}

def summary(rows,keys):
    ans=[]
    for k,g in sorted(group(rows,keys).items()):
        ok=[r for r in g if r['direction']]
        pairs=[avg(z) for z in group(ok,['pair']).values()]
        ans.append(dict(zip(keys,k),total=len(g),scored=len(ok),pairs=len(pairs),
                        **{m:round(100*x,3) for m,x in avg(pairs).items()} if pairs else {m:'' for m in metrics}))
    return ans
if __name__ == "__main__":
    results=test(train,held,'main')
    assert len(results)==66
    no_xyn=[x for x in train if x['family_id'] not in ('GH10','GH11')]
    assert len(no_xyn)==41
    extra=test(no_xyn,[x for x in held if x['paper']=='XynA'],'exclude_GH10_GH11')
    write('comparisons',results+extra)
    write('sites',summary(results+extra,['run','paper','site']))
    write('papers',summary(results+extra,['run','paper']))
    write('pairs',summary(results+extra,['run','paper','site','pair']))
    for tag,rs in [('all',results),('25-40C',[r for r in results if r['paper'] in ('PCL','XynA')]),('hot',[r for r in results if r['paper'] not in ('PCL','XynA')])]:
        ok=[r for r in rs if r['direction']]
        print(tag,len(ok),Counter((r['M2_rbf'],r['M3']) for r in ok))
        for key in (['pair'],['paper','site'],['paper']):
            sums=summary(rs,key)
            print(key,[round(mean(z[m] for z in sums if z[m]!=''),2) for m in metrics])
    # Check the three implementations against the historical held-out predictions.
    arch=read(root/'ephod/matched-baselines/development_predictions.csv')
    oldpred={(r['observation_id'],r['model']):float(r['prediction']) for r in arch if r['cohort']=='matched_ephod' and r['protocol']=='joint_strict' and r['task_id']==audit.TASK and r['model'] in models}
    errors=[]
    for fold in set(groups.values()):
        fitting=[x for i,x in frozen.items() if groups[i]!=fold]
        testing=[x for i,x in frozen.items() if groups[i]==fold]
        output=predict(fitting,testing)
        errors.extend(abs(pred-oldpred[r['observation_id'],m]) for m in models for r,pred in zip(testing,output[m]))
    print('replay',len(errors),max(errors))
    assert max(errors)<1e-5 and len(errors)==186
    def wt(r):return any(names[i].endswith('WT') for i in r['pair'].split('|'))
    def score(label,rs):
        scored=[x for x in rs if x['direction']]
        for unit,keys in [('condition',None),('pair',['pair']),('site',['paper','site']),('paper',['paper'])]:
            tab=summary(scored,keys) if keys else [{m:r[m]*100 for m in metrics} for r in scored]
            yield dict(panel=label,unit=unit,n=len(tab),**{m:round(mean(z[m] for z in tab),2) for m in metrics})
    panels={'all':results,'ambient':[r for r in results if r['paper'] in ('PCL','XynA')],'hot':[r for r in results if r['paper'] not in ('PCL','XynA')],'WT_only':[r for r in results if wt(r)],'no_BSP165':[r for r in results if r['paper']!='BSP165'],'no_XynA':[r for r in results if r['paper']!='XynA'],'GH_excluded':extra+[r for r in results if r['paper']!='XynA']}
    for w in (1,3,5):
        altered=[]
        for r in held:
            if r['paper']=='BSP165':
                val=float(next(z for z in read(out/'fig4c.csv') if z['ph']==r['exposure_ph'])[r['construct_id'][5:]])
                r=dict(r,lower=str(max(0,val-w)),upper=str(val+w))
            altered.append(r)
        panels['digitize_'+str(w)]=test(train,altered,'width')
    write('audit',[r for label,rs in panels.items() for r in score(label,rs)])
