"""Check frame arithmetic and evaluate the two scheduling models. Python 3 + NumPy 2."""
import csv, sys
from pathlib import Path
import numpy as np
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results/v1'
rows=list(csv.DictReader((base/'frames.csv').open()))
for r in rows:
    for k in r.keys()-{'mode'}:r[k]=int(r[k])
    assert not (r['missing'] or r['duplicate'])
    assert r['ordinary_hits']+r['excluded_tile_hits']==r['all_hits']
    assert r['pad_cols']+r['empty_cols']+r['active_cols']==32*r['tiles']
    assert r['inc32']==r['active_cols'] and r['inc1']==r['ordinary_hits']
    assert r['degree_sum']<=r['ordered_sum']<=32*r['tiles']-r['empty_rot']
    assert r['empty_tiles']*32<=r['empty_rot']
    for h in (1,2,4,8,16,32):
        assert r[f'inc{h}']<=32*r[f'packs{h}']
        assert r['ordinary_hits']<=h*r[f'inc{h}']
data={(r['mode'],r['seed'],r['frame']):r for r in rows}
assert len(data)==len(rows)==150
for seed in (101,202):
    for i in range(33):assert data['live',seed,i]['step']==31*i
    for i in range(21):
        a,b=(data[m,seed,i] for m in ('snap','sorted'))
        assert a['rebuild'] and b['rebuild']
        assert abs(a['all_hits']-b['all_hits'])<=5
for mode in ('live','sorted','snap'):
    g=[r for r in rows if r['mode']==mode]
    def avg(k):return sum(r[k] for r in g)/len(g)
    t=avg('tiles')
    v=avg('ordinary_hits')
    print(mode,'frames',len(g),'rebuilds',sum(r['rebuild'] for r in g),'tiles',t,'all',avg('all_hits'),'ordinary',v,'special',avg('excluded_tile_hits'))
    for k,num in [('pad',32*avg('pad_cols')),('empty',32*avg('empty_cols')),('holes',32*avg('active_cols')-v),('hits',v)]:
        print(k,round(num,2),round(100*num/(1024*t),4))
    print('hits/active col',v/avg('active_cols'),'empty tiles %',100*avg('empty_tiles')/t)
    for k in ['empty_rot','ordered_sum','degree_sum']:
        n=avg(k)/t
        print(k,n,100*n/32)
    print('h slots reduction_pct Y_slots/current all_endpoints/current')
    for h in (32,16,8,4,2,1):
        p=avg(f'packs{h}')
        print(h,round(32*h*p),round(100*(1-h*p/(32*t)),3),round(p/t,3),round(p*(32+h)/(64*t),3))
    if mode=='live':
        for k in ('ordered_sum','ordinary_hits'):
            print(k,'per tile range',np.ptp([r[k]/r['tiles'] for r in g]),min(r[k]/r['tiles'] for r in g),max(r[k]/r['tiles'] for r in g))
print('max replay hit difference',max(abs(data['snap',s,i]['all_hits']-data['sorted',s,i]['all_hits']) for s in (101,202) for i in range(21)))
# Independent vectorized validation of the order bound for the example.
with np.load(base/'sample.npz') as a:
    m=a['mask']
    r=data['live',101,0]
    assert m.shape==a['Y'].shape==(r['tiles'],32)
    assert (a['Y']==8867).sum()==r['pad_cols']
    assert np.bitwise_count(m).sum()==r['ordinary_hits']
    i=np.arange(32)
    dx=np.zeros(m.shape,int)
    dy=dx.copy()
    cx=dx.copy()
    cy=dx.copy()
    empty=0
    for k in range(32):
        j=(i+k)%32
        active=(m[:,j]>>i)&1
        update=1+np.maximum(dx,dy[:,j])
        dx=np.where(active,update,dx)
        dy[:,j]=np.where(active,update,dy[:,j])
        cx+=active
        cy[:,j]+=active
        empty+=(~active.any(1)).sum()
    assert empty==r['empty_rot']
    assert np.maximum(cx.max(1),cy.max(1)).sum()==r['degree_sum']
    assert dx.max(1).sum()==r['ordered_sum']
print('sample and frame checks passed')
windows=list(csv.DictReader((base/'windows.csv').open()))
for w in windows:
    for k in w:w[k]=float(w[k]) if k=='max_displacement_nm' else int(w[k])
    assert w['max_displacement_nm']<=.07 and w['steps']>0
    for k in ('hits','used','ordered'):
        assert w['step_'+k+'_sum']<=w['union_'+k]*w['steps']<=w['bound_'+k]*w['steps']
    assert w['bound_ordered']<=w['bound_used']<=32*w['tiles']
for s in [101,202,None]:
    ws=[w for w in windows if s is None or w['seed']==s]
    if s:
        start=0
        for w in ws:
            assert w['start']==start
            start+=w['steps']
        assert start<=127
    steps=sum(w['steps'] for w in ws)
    tiles=sum(w['steps']*w['tiles'] for w in ws)
    print('seed',s,'complete lists',len(ws),'steps',steps,'mean length',steps/len(ws),'max shift',max(w['max_displacement_nm'] for w in ws))
    for m in ['step','union','bound']:
        def amount(k):return sum(w['step_'+k+'_sum'] if m=='step' else w[m+'_'+k]*w['steps'] for w in ws)
        d=amount('ordered')/tiles
        print(m,amount('hits')/steps,amount('used')/tiles,d,100*(1-d/32),'pct reduction, optimistic direct-only break-even us',326.962*(1-d/32))
with np.load(base/'window.npz') as a:
    w=windows[0]
    assert w['start']==0 and w['seed']==101
    assert np.array_equal(a['step'],np.arange(w['steps']))
    m=a['mask']
    assert np.bitwise_count(m).sum()==w['step_hits_sum']
    assert np.bitwise_count(np.bitwise_or.reduce(m,axis=0)).sum()==w['union_hits']
    assert (a['fresh'][1:]==0).all()
    print('first list lifetime checked')
