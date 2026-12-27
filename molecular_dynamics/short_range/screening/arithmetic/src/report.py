"""Offline analysis of raw CSVs. Percent savings use paired ratios, never percentages of a fitted total."""
from pathlib import Path
import sys,csv,json
import numpy as np
src=Path(__file__).resolve().parent
old=src.parents[1]/'ordered/results/v1'
d=Path(sys.argv[1])
def read(name,folder=d):
    with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def save(name,header,rows):
    with (d/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split())
        for row in rows:w.writerow([float(x) if isinstance(x,np.floating) else x for x in row])
def stats(y):return list(np.round(np.percentile(y,[25,50,75]),7))
orig=read('ns_ordered_101',old)
assert len(orig)==2001
baseline=read('audit_ordered')
labels='ordered sum load lj combo nr1 nr1only unroll spec mask'.split()
altered={'nr1','nr1only'}
errors=[]
for v in labels+['inline']:
    rows=read('audit_'+v)
    assert [int(x['frame']) for x in rows]==list(range(100))
    err=np.abs(np.array([[float(r[k]) for k in ('relative_l2','max_component','energy_delta')] for r in rows]))
    assert np.isfinite(err).all()
    mismatches=[sum(r[k]!=b[k] for r,b in zip(rows,baseline)) for k in ('force_sha256','energy_sha256')]
    if v not in altered:
        assert rows==baseline and read('verify_'+v)==orig[:5]
    else:
        assert rows==read('audit_nr1') and read('verify_'+v)==read('verify_nr1')
    errors.append([v,len(rows),*mismatches,*np.max(err,axis=0)])
save('errors','variant frames force_mismatches energy_mismatches max_rel_l2 max_force_component max_abs_energy_delta',errors)
blocks=read('stage_blocks')
K,G,L,V,U=[sum(int(r[k]) for r in blocks) for k in 'groups active_groups lj_groups valid_lanes valid_lj_lanes'.split()]
assert (K,G,L,V,U)==(1204785,652599,248718,1860080,287100)
assert len(blocks)==2217 and all(float(r['max_abs'])==0 for r in read('stage_accuracy'))
assert all(int(x['n'])==(U if x['quantity'].startswith('lj') else V) for x in read('lane_errors'))
hist=read('lookup')
assert len(hist)==2049 and sum(int(r['issued']) for r in hist)==G*4 and sum(int(r['valid']) for r in hist)==V
for r in read('isa'):
    assert int(r['refinements'])==(1 if r['variant']=='nr1' else 2)
    assert (int(r['bytes_per_load']),int(r['pairwise_adds']))==((16,6) if r['variant']=='ordered' else (8,3))
memory=[('hit_r2',16*G,16*G),('hit_xyz',48*G,48*G),('hit_mask',16*G,16*G),('j_id',4*G,4*G),
        ('j_lj',4*(G+L),8*G),('j_charge',4*G,4*G),('scale_lut',64*G,32*G),
        ('j_force_load_store',32*G,32*G),('block_force_load_store',128*len(blocks),128*len(blocks))]
memory.append(('listed_items',sum(t[1] for t in memory),sum(t[2] for t in memory)))
save('traffic','item ordered_B combo_B ordered_MiB combo_MiB',[[k,a,b,a/2**20,b/2**20] for k,a,b in memory])
if 'pre' in sys.argv:sys.exit()
raw=read('stage_times')
rounds=31
x={(int(r['round']),r['variant']):float(r['ms']) for r in raw}
assert len(x)==len(raw)==rounds*17
stops='screen estimate newton1 invR_r lj charge_index gather interp combine scale i_force reduce full no_lj no_coul energy plugin'.split()
z={k:np.array([x[i,k] for i in range(rounds)]) for k in stops}
pairs=list(zip(stops[:12],stops[1:13]))+[
    ('screen','invR_r'),('lj','scale'),('scale','full'),('screen','full'),('no_lj','full'),('no_coul','full'),('full','energy'),('full','plugin')]
save('marginal','from to q25_ms median_ms q75_ms positive_rounds median_ns_per_valid_pair',
     [[a,b,*stats(z[b]-z[a]),sum(z[b]>z[a]),np.median(z[b]-z[a])*1e6/V] for a,b in pairs])
save('stops','stage q25_ms median_ms q75_ms',[[v,*stats(z[v])] for v in stops])
med=[];paired=[]
for suite,vs,n,steps in [('bench',labels,10,500),('confirm',['ordered','combo','inline'],6,1500)]:
    rr=read(suite)
    by={(r['label'],int(r['round'])):r for r in rr}
    assert len(by)==len(rr)==n*len(vs)
    values={}
    for v in vs:
        group=[by[v,i] for i in range(n)]
        assert sorted(int(r['slot']) for r in group)==sorted(list(range(len(vs)))*(n//len(vs)))
        for i,r in enumerate(group):
            e=read(f'{suite}_{v}_{i}')
            assert int(r['steps'])==steps and len(e)==steps//250+1
            target=read('verify_nr1') if v in altered else orig
            assert all(float(a['total'])==float(b['total']) and a['step']==b['step'] for a,b in zip(e,target))
        metrics='wall_s loop_s rss_bytes footprint_bytes instructions cycles'.split()
        t=np.array([[float(r[k]) for k in metrics] for r in group])
        t[:,2:4]/=2**20
        assert (t>0).all() and (t[:,0]>t[:,1]).all()
        values[v]=t
        med.append([suite,v,n,steps,*np.median(t,axis=0)])
    contrasts=[('ordered',v) for v in vs[1:]]
    if suite=='bench':contrasts.extend([('spec','lj'),('mask','lj'),('lj','combo'),('combo','nr1'),('combo','unroll')])
    else:contrasts.append(('combo','inline'))
    for a,b in contrasts:
        for j,k in enumerate('wall_s loop_s rss_MiB footprint_MiB instructions cycles'.split()):
            m=values[a][:,j]/values[b][:,j]
            diff=100*(1-1/m)
            paired.append([suite,a,b,k,*stats(diff),sum(diff>0),np.median(m)])
save('medians','suite variant rounds steps wall_s loop_s rss_MiB footprint_MiB instructions cycles',med)
save('paired','suite base variant metric q25_pct_saved median_pct_saved q75_pct_saved wins median_speedup',paired)
long=[('ordered',orig),('combo',read('ns_combo_101')),('nr1_50ps',read('ns_nr1_25000_101'))]
long.append(('nr1',read('ns_nr1_101')))
drift=[]; identity=[]
for label,seq in long:
    size=101 if label=='nr1_50ps' else 2001
    assert len(seq)==size and [int(r['step']) for r in seq]==list(range(0,size*250,250))
    assert all(abs(float(r['kinetic'])+float(r['potential'])-float(r['total']))<1e-8 for r in seq)
    if label=='combo':assert seq==orig
    if label.startswith('nr1'):assert seq[:101]==long[2][1] and seq[:5]==read('verify_nr1')
    mismatch=[sum(r[k]!=o[k] for r,o in zip(seq,orig)) for k in ('x_sha256','v_sha256','f_sha256','ek_sha256')]
    identity.append([label,size,*mismatch])
    t,e=np.array([[float(r[k]) for k in ('ps','total')] for r in seq]).T
    windows=[(0,50)] if size==101 else [(0,1000),(0,50),(0,500),(500,1000)]+[(i,i+100) for i in range(0,1000,100)]
    for start,end in windows:
        m=(t>=start)&(t<=end);u,y=t[m],e[m]
        slope,c=np.polyfit(u,y,1)
        drift.append([label,start,end,len(u),slope,np.sqrt(np.mean((y-slope*u-c)**2)),y[-1]-y[0],np.ptp(y)])
save('drift','variant start_ps end_ps samples slope_kJ_mol_ps detrended_rms_kJ_mol delta_kJ_mol peak_to_peak_kJ_mol',drift)
save('identity','variant samples x_mismatch v_mismatch f_mismatch ek_mismatch',identity)
raw=read('direct_times')
x={(int(r['round']),r['variant']):float(r['ms']) for r in raw}
assert len(x)==len(raw)==31*11
direct=[]
for v in labels+['inline']:
    u=np.array([x[i,'ordered'] for i in range(31)])
    a=np.array([x[i,v] for i in range(31)])
    assert (a>0).all()
    direct.append([v,*stats(a),*stats(100*(1-a/u)),sum(a<u),np.median(u/a)])
save('direct','variant q25_ms median_ms q75_ms q25_pct_saved median_pct_saved q75_pct_saved wins median_speedup',direct)
for row in read('direct_accuracy'):
    err=float(row['relative_l2'])
    assert 0<err<1e-4 if row['variant'] in altered else err==0
runs=read('lj_transitions')
assert len(runs)==len(blocks)
assert all((r['block'],r['groups'],r['lj_groups'])==(b['block'],b['active_groups'],b['lj_groups']) for r,b in zip(runs,blocks))
assert sum(int(r['changes']) for r in runs)==322920
for v,states in long:
    if v=='nr1_50ps':continue
    replay=read('separation_'+v)
    assert len(replay)==30 and [int(r['step']) for r in replay]==[0,1,2,5,10,20,50,100,150,200]+list(range(250,5001,250))
    if v=='combo':assert replay==read('separation_ordered')
    for r in replay:
        step=int(r['step'])
        metrics=np.array([float(r[k]) for k in 'rms_nm max_nm ca_rms_nm v_rms_nm_ps f_rel_l2 delta_E_kJ_mol'.split()])
        assert np.isfinite(metrics).all() and (v=='nr1' or (metrics==0).all())
        if step%250==0:
            row=states[step//250]
            assert all(r[k]==row[k] for k in r if k.endswith('_sha256'))
            assert abs(metrics[-1]-(float(row['total'])-float(orig[step//250]['total'])))<1e-8
rr=read('inverse_times')
x={(int(r['round']),r['variant']):float(r['ms']) for r in rr}
assert len(x)==len(rr)==31*4
prev=None;inv=[]
for v in ('read','estimate','newton1','invR_r'):
    ms=np.array([x[i,v] for i in range(31)])
    if prev is None:ref=prev=ms
    inv.append([v,*stats(ms),*stats(ms-prev),*stats(ms-ref)])
    prev=ms
save('inverse','variant q25_ms median_ms q75_ms add_q25_ms add_median_ms add_q75_ms vs_read_q25_ms vs_read_median_ms vs_read_q75_ms',inv)
