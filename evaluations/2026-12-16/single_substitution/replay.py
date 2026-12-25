"""Replay the same 13 archived models on pairs differing at one chain position."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean, median
import sys

out = Path(__file__).resolve().parent
repo = out.parents[2]
sys.path.insert(0, str(repo / 'datasets/alkaliprotein'))
import audit_condition_preferences as audit

root = repo / 'outputs/alkali-mac-training'
folder = root / 'ephod/matched-baselines'
views = root / 'views'


def read(path, digest=None):
    if digest:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def save(name, table):
    with (out/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(table[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)


def summarize(rows, model):
    by_study, by_pair = defaultdict(list), defaultdict(list)
    results, margins, losses = [], [], []
    for row in rows:
        delta = row[model] * row['direction']
        value = 0.5 if abs(delta) <= 1e-9 else float(delta > 0)
        results.append(value)
        by_study[row['study_id']].append(value)
        by_pair[row['pair_id']].append(value)
        margins.append(abs(delta))
        losses.append(row['min_gap_pp']*(1-value))
    return dict(model=model, n=len(rows), distinct_pairs=len(by_pair), studies=len(by_study),
                correct=results.count(1), incorrect=results.count(0), ties=results.count(.5),
                pooled_pct=round(100*mean(results),3),
                study_macro_pct=round(100*mean(map(mean,by_study.values())),3),
                pair_macro_pct=round(100*mean(map(mean,by_pair.values())),3),
                median_abs_prediction_gap_pp=round(median(margins),6),
                min_gap_weighted_pct=round(100*(1-sum(losses)/sum(r['min_gap_pp'] for r in rows)),3))


def main():
    frozen, groups, _, _, _ = audit._read_inputs(root.parent)
    manifest = json.loads((views/'views_manifest.json').read_text())
    chains = {}
    for row in read(views/'constructs.csv',manifest['tables']['constructs.csv']['sha256']):
        if row['chain_count']=='1':
            chain, = json.loads(row['chains_json'])
            seq = chain['sequence']
            assert len(seq)==chain['length'] and hashlib.sha256(seq.encode()).hexdigest()==chain['sequence_sha256']
            chains[row['construct_id']] = seq
    reference = read(out.parent/'review_scores.csv')
    models = [r['model'] for r in reference]
    preds = defaultdict(dict)
    metrics = json.loads((folder/'development_metrics.json').read_text())
    for r in read(folder/'development_predictions.csv',metrics['prediction_table_sha256']):
        if (r['protocol'],r['cohort'],r['task_id']) != ('joint_strict','matched_ephod',audit.TASK):
            continue
        m,i = r['model'],r['observation_id']
        assert i not in preds[m] and groups[i]==r['group_id'] and frozen[i]['construct_id']==r['construct_id']
        preds[m][i]=float(r['prediction'])
    assert len(models)==13 and set(models)==set(preds) and all(p.keys()==frozen.keys() for p in preds.values())
    pairs, ids, skipped = [], {}, []
    for i,j in combinations(sorted(frozen),2):
        x,y = frozen[i],frozen[j]
        if not all(x[k] and x[k]==y[k] for k in (*audit.CONTEXT,'batch_id','exposure_id')):
            continue
        if not all(z[k] for z in (x,y) for k in audit.AXES):
            continue
        assert groups[i]==groups[j] and all(x[k]==y[k] for k in audit.AXES)
        a,b = (chains[z['construct_id']] for z in (x,y))
        assert a!=b
        d=sum(u!=v for u,v in zip(a,b)) if len(a)==len(b) else 'length_change'
        key=tuple(sorted((a,b)))
        pid=ids.setdefault(key, f'P{len(ids)+1:02}')
        lo,hi=audit._interval(x)
        low,high=audit._interval(y)
        direction=audit.direction((lo,hi),(low,high))
        row=dict(pair_id=pid,study_id=x['study_id'],holdout_group=groups[i],obs_a=i,obs_b=j,
                 construct_a=x['construct_id'],construct_b=y['construct_id'],differences=d,
                 exposure_id=x['exposure_id'],direction=direction,min_gap_pp=float(max(0,lo-high,low-hi)))
        if not direction:
            skipped.append(row)
            continue
        row.update({m:preds[m][i]-preds[m][j] for m in models})
        pairs.append(row)
    assert len(pairs)==51 and len(skipped)==7
    for r in reference:
        s=summarize(pairs,r['model'])
        assert all(s[k]==int(r[k]) for k in ('correct','incorrect','ties'))
        assert abs(s['study_macro_pct']-float(r['study_macro_pct']))<.006
    single=[r for r in pairs if r['differences']==1]
    study=sorted(set(r['study_id'] for r in single))
    save('single.csv',single)
    save('scores.csv',[summarize(single,m) for m in models])
    save('by_study.csv',[dict(study_id=k,**summarize([r for r in single if r['study_id']==k],m)) for k in study for m in models])
    save('excluded.csv',[{k:v for k,v in r.items() if k not in models} for r in pairs+skipped if r not in single])
    print(Counter(r['differences'] for r in pairs), Counter(r['differences'] for r in skipped))
    print('groups',len(set(r['holdout_group'] for r in single)), 'median minimum gap',median(r['min_gap_pp'] for r in single))
    print('M2',Counter((r['pair_id'],r['M2']*r['direction']>0) for r in single))
    print('M2 gaps below 1pp',sum(abs(r['M2'])<1 for r in single))


if __name__=='__main__':
    main()
