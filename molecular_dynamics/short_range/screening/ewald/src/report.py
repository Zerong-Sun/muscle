"""Recompute tables and validate evidence. The archived combo trajectory is the control."""
from pathlib import Path
import sys,csv,json
import numpy as np
from fit import variants
from consistency import evaluate
d=Path(sys.argv[1])
old=Path(__file__).resolve().parents[2]/'arithmetic/results/v1'
labels=['combo',*variants]
all_labels=labels+['hybrid']
follow_labels=['combo','ratio','hybrid','joint']
def read(name,folder=d):
    with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def save(name,fields,rows):
    with (d/(name+'.csv')).open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(fields.split())
        for r in rows:w.writerow([float(x) if isinstance(x,np.floating) else x for x in r])
def quant(a):return list(np.percentile(a,[25,50,75]))
def differences(a,b):
    p=(1-b/a)*100
    return [*quant(p),int(sum(p>0)),np.median(a/b)]
def data(seq,keys):
    vals=np.array([[float(r[k]) for k in keys.split()] for r in seq])
    assert np.isfinite(vals).all()
    return vals
origin=read('ns_combo_101',old)
assert len(origin)==2001
assert read('verify_combo')==origin[:5]
assert read('verify_tabledual')==read('verify_combo')
for a,b in [('pack','dual'),('half','dual'),('square','dual'),('joint','tight')]:
    assert read('verify_'+a)==read('verify_'+b)
    assert read('audit_'+a)==read('audit_'+b)
for r,b in zip(read('audit_combo'),read('audit_combo',old),strict=True):
    assert r['force_sha256']==b['force_sha256'] and r['energy_sha256']==b['energy_sha256']
assert read('audit_combo')==read('audit_tabledual')
audit=[]
for v in all_labels+['ref']:
    x=read('audit_'+v)
    assert [int(r['frame']) for r in x]==list(range(100))
    val=data(x,'relative_l2 max_component energy_delta ref_l2 ref_max_component ref_energy_delta')
    audit.append([v,len(x),*np.abs(val).max(axis=0),np.sqrt(np.mean(val[:,3]**2)),np.sqrt(np.mean(val[:,5]**2)),np.mean(val[:,5])])
save('audit','variant frames max_l2_combo max_component_combo max_energy_combo max_l2_ref max_component_ref max_energy_ref rms_l2_ref rms_energy_ref mean_energy_ref',audit)
save('consistency','variant samples rms peak rms_tail min_S min_U',evaluate(read('coefficients')))
a=read('accuracy')
assert len(a)==len(labels)*10
for v in labels:
    for sample,n in [('snapshot',1860080),('grid',1048577)]:
        group={r['quantity']:r for r in a if r['variant']==v and r['sample']==sample}
        assert len(group)==(6 if sample=='snapshot' else 4)
        assert int(group['S']['n'])==int(group['U']['n'])==n
        assert np.all(data(group.values(),'rms peak')>=0)
for v in ('dual','square','pack','half','tight','joint'):
    for x,y in zip([r for r in a if r['variant']==v],[r for r in a if r['variant']=='dual']):
        if x['quantity'] in ('S','radial','S_tail'):
            assert all(x[k]==y[k] for k in ('bias','rms','peak'))
blocks=read('stage_blocks',old)
counts={i:sum(int(r['active_groups']) for r in blocks if int(r['pbc'])==i) for i in (1,2,3)}
assert sum(counts.values())==652599
isa={(r['variant'],int(r['pbc'])):r for r in read('isa')}
def traffic(v,k):return sum(n*int(isa[v,i][k]) for i,n in counts.items())
mem=[]
for v in all_labels:
    lut=traffic(v,'table_B');reload=traffic(v,'reload_B');spill=traffic(v,'spill_B')
    assert lut==(20883168 if v in ('combo','tabledual') else 0)
    assert not spill
    mem.append([v,traffic(v,'table_loads'),lut/2**20,reload/2**20,(lut+reload)/2**20,traffic(v,'instructions'),traffic(v,'fmla')])
save('traffic','variant indexed_loads table_MiB folded_reload_MiB sum_two_MiB loop_instructions loop_fmla',mem)
if 'pre' in sys.argv:sys.exit()
long={'combo':origin}
for v in ['dual','compact','joint','ratio','hybrid']:
    long[v]=read('ns_'+v+'_101')
if 'long' not in sys.argv:
    timing=[]
    for bench in ('direct','replay','follow_direct'):
        names=follow_labels if bench=='follow_direct' else labels
        rr=read(bench+'_times')
        by={(r['variant'],int(r['round'])):float(r['ms']) for r in rr}
        assert len(by)==len(rr)==31*len(names)
        for v in names:
            t=np.array([by[v,i] for i in range(31)])
            assert (t>0).all()
            if v=='combo':base=t
            timing.append([bench,v,*quant(t),*differences(base,t)])
    save('micro','test variant q25_ms median_ms q75_ms q25_pct median_pct q75_pct wins speedup',timing)
    med=[];paired=[]
    for suite,vs,n,steps in [('bench',labels,8,500),('confirm',['combo','tabledual','dual','joint','tight','compact'],6,1500),('follow',follow_labels,8,1500)]:
        rr=read(suite)
        by={(r['label'],int(r['round'])):r for r in rr}
        assert len(rr)==len(by)==n*len(vs)
        metrics='wall_s loop_s rss_bytes footprint_bytes instructions cycles'
        values={}
        for v in vs:
            rows=[by[v,i] for i in range(n)]
            slots=[int(r['slot']) for r in rows]
            assert all(i+j==len(vs)-1 for i,j in zip(slots[::2],slots[1::2]))
            for i,row in enumerate(rows):
                seq=read(f'{suite}_{v}_{i}')
                ref=read('verify_'+v) if steps==500 else long[{'tabledual':'combo','tight':'joint'}.get(v,v)]
                assert int(row['steps'])==steps and len(seq)==1+steps//250
                assert all(all(a[k]==b[k] for k in a) for a,b in zip(seq,ref))
            t=data(rows,metrics); t[:,2:4]/=2**20
            assert (t>0).all() and (t[:,0]>t[:,1]).all()
            values[v]=t;med.append([suite,v,n,steps,*np.median(t,axis=0)])
        contrasts=[('combo',v) for v in vs[1:]]+[('dual','joint'),('joint','tight'),('dual','compact'),('tabledual','joint'),('tabledual','tight')]
        if suite=='follow':contrasts=[('combo',v) for v in vs[1:]]+[('ratio','hybrid')]
        if suite=='bench':contrasts+=[('square','dual'),('dual','pack'),('split','quad'),('horner','split')]
        for a,b in contrasts:
            for j,key in enumerate('wall_s loop_s rss_MiB footprint_MiB instructions cycles'.split()):
                paired.append([suite,a,b,key,*differences(values[a][:,j],values[b][:,j])])
    save('medians','suite variant rounds steps wall_s loop_s rss_MiB footprint_MiB instructions cycles',med)
    save('paired','suite base variant metric q25_pct median_pct q75_pct wins speedup',paired)
drift=[];identity=[]
for v,seq in long.items():
    assert len(seq)==2001 and [int(r['step']) for r in seq]==list(range(0,500001,250)) and seq[:5]==read('verify_'+v)
    t,e,k,u=data(seq,'ps total kinetic potential').T
    assert (np.abs(e-u-k)<1e-8).all()
    for start,end in [(0,1000),(0,50),(0,500),(500,1000)]+[(i,i+100) for i in range(0,1000,100)]:
        take=(t>=start)&(t<=end)
        a=t[take];b=e[take]
        slope,c=np.polyfit(a,b,1)
        drift.append([v,start,end,len(a),1000*slope,np.std(b-slope*a-c),b[-1]-b[0],np.ptp(b)])
    for base in ('combo','dual','ratio'):
        diff=[sum(x[key]!=y[key] for x,y in zip(seq,long[base])) for key in ['x_sha256','v_sha256','f_sha256','ek_sha256']]
        identity.append([base,v,*diff])
        if (base,v) in [('dual','joint'),('ratio','hybrid')]:assert diff[:3]==[0,0,0]
save('drift','variant start_ps end_ps samples slope_kJ_mol_ns detrended_rms_kJ_mol delta_kJ_mol span_kJ_mol',drift)
save('identity','base variant x_mismatch v_mismatch f_mismatch ek_mismatch',identity)
changes=[]
for u0,j0 in [('dual','joint'),('ratio','hybrid')]:
    j=data(long[j0],'ps total kinetic potential')
    u=data(long[u0],'ps total kinetic potential')
    assert (j[:,2]==u[:,2]).all()
    de=j[:,3]-u[:,3]
    changes.append([u0,j0,len(j),de.mean(),np.sqrt(np.mean(de**2)),de.std(),np.max(abs(de)),1000*np.polyfit(j[:,0],de,1)[0]])
save('same_positions','base variant samples mean_delta rms_delta std_delta peak_abs_delta slope_kJ_mol_ns',changes)
