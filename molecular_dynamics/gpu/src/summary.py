"""Combine independent seeds without treating windows as replicates."""
import csv
import numpy as np
from pathlib import Path
def read(name):return list(csv.DictReader(Path(name+'.csv').open()))
fast='wg128-narrow-dual-wide'
with open('long_summary.csv','w') as out:
    w=csv.writer(out)
    w.writerow('variant seed slope_kJ_mol_ns slope_vs_stock_pct residual_RMS_kJ_mol max_constr_nm rms_constr_nm last_CA_rmsd_nm x_matches v_matches f_matches'.split())
    for seed in ['101','202']:
        stock=read('ns_stock_'+seed)
        for variant in ['stock',fast,fast+'-center']:
            data=read('ns_'+variant+'_'+seed)
            a=next(r for r in read('drift') if r['variant']==variant and r['seed']==seed and r['start_ps']=='0' and r['end_ps']=='1000')
            b=[r for r in read('geometry') if r['variant']==variant and r['seed']==seed]
            assert len(data)==2001 and len(b)==21
            if variant=='stock':slope=float(a['slope_kJ_mol_ns'])
            w.writerow([variant,seed,a['slope_kJ_mol_ns'],100*(float(a['slope_kJ_mol_ns'])/slope-1),a['residual_RMS_kJ_mol'],
                       max(float(r['max_abs_constraint_nm']) for r in b),np.sqrt(np.mean([float(r['rms_constraint_nm'])**2 for r in b])),b[-1]['CA_rmsd_nm'],
                       *[sum(x[k]==y[k] for x,y in zip(data,stock)) for k in ['x','v','f']]])
with open('cross.csv','w') as out:
    w=csv.writer(out);w.writerow('stage baseline candidate metric median_reduction_pct wins rounds'.split())
    for stage in ['confirm','follow']:
        rows=read(stage)
        names=sorted(set(r['variant'] for r in rows))
        for v in names:
            for control in names:
                if control==v:continue
                for metric in ('wall_s','loop_s','rss_MiB'):
                    def values(name):
                        return np.array([float(r[metric]) for r in sorted(rows,key=lambda r:int(r['round'])) if r['variant']==name])
                    delta=1-values(v)/values(control)
                    w.writerow([stage,control,v,metric,np.median(delta)*100,(delta>0).sum(),len(delta)])
