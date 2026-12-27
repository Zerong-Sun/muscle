"""Deterministic summaries. Never pool or discard order reversals or slow runs."""
from collections import defaultdict
import csv
from statistics import median,mean
from pathlib import Path

baseline='wg128-narrow-dual-wide-center-motion-rank'
test=baseline+'-tierfusel'
stages={
    'pilot':(2,1000,[baseline]+[baseline+'-'+s for s in ('tier','tiershort','tierall','tierlong')]),
    'fusion':(2,1000,[baseline,baseline+'-tierfuse',test]),
    'confirm':(8,5000,[baseline,test]),
    'control':(6,2000,[test+'all',test]),
    'repeat':(8,5000,[baseline,test]),
    'radius':(6,2000,[baseline,baseline+'-tierfuse',test]),
}

def read(folder,name):
    with (Path(folder)/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def summarize(src,dst):
    with (dst/'timings.csv').open('x') as f,(dst/'pairs.csv').open('x') as g:
        w=csv.writer(f)
        w.writerow('stage control test metric pairs base_med_s test_med_s median_saving_pct wins min_pct max_pct'.split())
        pairs=csv.writer(g)
        pairs.writerow('stage round seed control test control_first wall_pct loop_pct base_wall_s test_wall_s'.split())
        for stage,(n,steps,variants) in stages.items():
            data=read(src,stage)
            assert len(data)==n*len(variants)
            index={(r['variant'],int(r['round'])):r for r in data}
            assert len(data)==len(index)
            for i in range(n):
                order=[r['variant'] for r in data if int(r['round'])==i]
                assert sorted(order)==sorted(variants)
                assert [int(index[v,i]['order']) for v in order]==list(range(len(order)))
                if i%2:assert order==previous[::-1]
                previous=order
            control=variants[0]
            for v in variants[1:]:
                diff=defaultdict(list)
                for i in range(n):
                    a,b=index[control,i],index[v,i]
                    assert int(a['steps'])==int(b['steps'])==steps
                    assert a.get('seed')==b.get('seed')
                    for key in ('wall_s','loop_s'):
                        diff[key].append(100*(1-float(b[key])/float(a[key])))
                    pairs.writerow([stage,i,a.get('seed','101'),control,v,int(int(a['order'])<int(b['order'])),
                                    diff['wall_s'][-1],diff['loop_s'][-1],a['wall_s'],b['wall_s']])
                for key,percent in diff.items():
                    values=[median(float(index[name,i][key]) for i in range(n)) for name in (control,v)]
                    w.writerow([stage,control,v,key,n,*values,median(percent),
                                sum(x>0 for x in percent),min(percent),max(percent)])

    with (dst/'storage.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow('bits split lists slots raw_B coded_B saving_pct gap1_pct gap2to9_pct payload_B offset_B fixed_B x_base_B'.split())
        data=read(src,'deltas')
        assert len(data)==152
        for bits in '24':
            for split in ('0','1','local'):
                rows=[r for r in data if (r['bits'],r['split'])==(bits,split)]
                if split=='local':rows=[r for r in read(src,'local') if r['bits']==bits]
                assert len(rows)==38
                def total(key):return sum(int(r[key]) for r in rows)
                w.writerow([bits,split,len(rows),total('verified'),total('raw_B')/38,total('coded_B')/38,
                            100*(1-total('coded_B')/total('raw_B')),100*total('unit')/total('verified'),
                            100*total('small')/total('verified'),total('payload_B')/38,total('offset_B')/38,
                            total('fixed_B')/38,1112 if split=='local' else 0])
    with (dst/'maintenance.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow('bits method rounds median_us_step min_us_step max_us_step'.split())
        data=read(src,'decode')
        for bits in '24':
            for mode in ('raw','coded'):
                g=[r for r in data if r['bits']==bits and r['method']==mode]
                means=[mean(float(r['us']) for r in g if int(r['round'])==i) for i in range(8)]
                w.writerow([bits,mode,len(means),median(means),min(means),max(means)])
    with (dst/'encoding.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow('bits rounds median_us_list min_us_list max_us_list amortized_us_step'.split())
        data=read(src,'encode')
        for bits in '24':
            costs=[sum(float(r['us']) for r in data if r['bits']==bits and int(r['round'])==i)
                   for i in range(8)]
            w.writerow([bits,len(costs),median(costs),min(costs),max(costs),median(costs)/7])
    with (dst/'work.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow('version samples fresh stored delayed skipped executed per_sample vs_v2_pct'.split())
        old=Path(__file__).resolve().parent.parent/'results/v2'
        for mode,folder,filename in [('V2',old,'device'),('tierfuse',src,'medium_coverage'),
                                     ('tierfusel',src,'tier_coverage')]:
            rows=[r for r in read(folder,filename) if r['frame']!='1']
            assert len(rows)==256
            def count(k):return sum(int(r.get(k,'0')) for r in rows)
            actual=count('tiles')-count('skipped_tiles')
            if mode=='V2':ref=actual
            w.writerow([mode,len(rows),count('rebuild'),count('tiles'),count('late_tiles'),
                        count('skipped_tiles'),actual,actual/len(rows),100*(actual/ref-1)])
