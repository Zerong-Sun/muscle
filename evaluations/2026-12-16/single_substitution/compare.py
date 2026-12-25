"""Audit three frozen model directions per unique pair, without fitting."""
from replay import read, save, out, folder, views, audit
from collections import Counter, defaultdict
from itertools import combinations
import json
from statistics import mean
from mac_training_baselines import LOCAL_MOTIFS, sequence_features

models = ['M2','M2_rbf','M3']
study = '10.1038/s41598-024-57819-z'
chains = {r['construct_id']: r for r in read(views/'constructs.csv')}
obs = {r['observation_id']: r for r in read(views/'observations.csv')}
data = defaultdict(list)
for r in read(out/'single.csv'):
    data[r['pair_id']].append(r)

pairs=[]
for pid, rs in sorted(data.items()):
    row=rs[0]
    def name(r,k):
        return chains[r['construct_'+k]]['construct_name']
    ordered = {tuple(name(r,k) for k in ('ab' if int(r['direction'])>0 else 'ba')) for r in rs}
    assert len(ordered)==1
    high,low=ordered.pop()
    result=dict(pair_id=pid,study_id=row['study_id'],conditions=len(rs),higher=high,lower=low)
    margins={}
    for m in models:
        diff=[float(r[m])*int(r['direction']) for r in rs]
        assert all(x>1e-9 for x in diff) or all(x< -1e-9 for x in diff)
        result[m]=int(diff[0]>0)
        margins[m+'_mean_signed_gap_pp']=round(mean(diff),9)
    result['majority']=int(sum(result[m] for m in models)>=2)
    pairs.append(dict(**result,**margins))
assert len(pairs)==17
errors=[r for r in pairs if not r['M2']]
assert len(errors)==7 and all(r['study_id']==study for r in errors)
save('three_models.csv',pairs)
save('m2_errors.csv',errors)
for m,n in combinations(models,2):
    print(m,n,Counter((r[m],r[n]) for r in pairs))
for part in [pairs,errors,[r for r in pairs if r['study_id']==study],[r for r in pairs if r['study_id']!=study]]:
    print(len(part),[sum(r[m] for r in part) for m in models+['majority']])
print('majority errors',[r['pair_id'] for r in pairs if not r['majority']])
panel={}
folds=set()
for r in read(folder/'development_predictions.csv'):
    if (r['protocol'],r['cohort'],r['task_id'],r['study_id'])!=('joint_strict','matched_ephod',audit.TASK,study) or r['model'] not in models:
        continue
    i=r['observation_id']
    cid=r['construct_id']
    folds.add(r['fold_id'])
    panel.setdefault(cid,dict(name=chains[cid]['construct_name'],obs_id=i,measured_pct=float(obs[i]['value'])))[r['model']]=float(r['prediction'])
assert len(panel)==5 and len(folds)==1
save('xynr.csv',sorted(panel.values(),key=lambda r:-r['measured_pct']))
features=[]
for cid in panel:
    chain,=json.loads(chains[cid]['chains_json'])
    assert len(chain['sequence'])==360
    features.append(sequence_features([chain]))
print('constant motif counts',len(set(tuple(v[-len(LOCAL_MOTIFS):]) for v in features))==1)
print('features changed', [i for i,v in enumerate(zip(*features)) if len(set(v))>1])
print('fold',Counter((r['assignment'],obs[r['observation_id']]['family_id']) for r in read(views/'split_manifest.csv') if r['fold_id'] in folds and r['identity_threshold_pct']=='40' and obs[r['observation_id']]['task_id']==audit.TASK and obs[r['observation_id']]['model_eligible']=='true'))
