"""Recalculate tables from an archived run. Usage: python3 summarize.py results/v1."""
from pathlib import Path
import collections, csv, json, re, sys
import numpy as np

def generate(d):
    def write(file,headers,rows):
        with (d/file).open('w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(headers.split())
            w.writerows(rows)
    rows=[]
    windows=[]
    for key in ('gmx2','run2','gmx1','run1','fine','list','buffer'):
        fs=1 if key.endswith('1') else 2
        raw=(d/(key+'.time')).read_text()
        wall=float(raw.split()[0])
        rss=int(re.search(r'(\d+) +maximum resident',raw)[1])
        if key.startswith('run'):
            loop=json.loads((d/(key+'.json')).read_text())['seconds']
        else:
            log=(d/(key+'.txt')).read_text()
            loop=float(re.search(r'Time: +[\d.]+ +([\d.]+)',log)[1])
        t,e=np.loadtxt(d/(key+'.xvg')).T
        assert np.allclose(t,np.arange(101)/10) and np.isfinite(e).all()
        slope,b=np.polyfit(t,e,1)
        resid=e-(slope*t+b)
        windows.append([key,*[round(np.polyfit(t[sl],e[sl],1)[0],5)
                           for sl in (slice(0,51),slice(50,None),slice(10,None))]])
        rows.append([key,fs,wall,round(loop,4),round(864/wall,4),round(rss/2**20,3),
                     round(slope,6),round(slope*1e6/8867,3),round(np.std(resid),4)])
    write('runs.csv','case dt_fs real_s loop_s process_ns_per_day peak_rss_MiB slope_kJ_mol_ps slope_microkJ_mol_ps_particle residual_rms_kJ_mol',rows)
    write('windows.csv','case slope_0_5_ps slope_5_10_ps slope_1_10_ps',windows)
    heap=collections.defaultdict(collections.Counter)
    for row in csv.DictReader((d/'heap.csv').open()):
        heap[row['engine']][row['category']]+=int(row['live_bytes'])
    write('allocation.csv','engine module bytes MiB share_pct',(
        [k,m,n,round(n/2**20,3),round(100*n/sum(c.values()),3)]
        for k,c in heap.items() for m,n in c.most_common()))
    rules={'direct':'calculateDirectIxn','PME_finish_or_other':'PmeReciprocal',
           'neighbors':'NeighborList','constraints':'SETTLE|Constraints',
           'bonded':'Harmonic|Torsion','update':'VerletDynamics'}
    counts=collections.Counter()
    for row in csv.DictReader((d/'main_stack.csv').open()):
        match=next((k for k,r in rules.items() if re.search(r,row['openmm_stack'])),'other')
        counts[match]+=int(row['samples'])
    baseline=json.loads((d/'run2.json').read_text())['seconds']
    write('sampling.csv','path samples share_pct estimated_s_unprofiled',([k,n,round(100*n/sum(counts.values()),3),round(baseline*n/sum(counts.values()),3)]
        for k,n in counts.most_common()))
    groups=json.loads((d/'groups.json').read_text())
    write('forces.csv','group median_ms q25_ms q75_ms',([k,*np.round(1000*np.percentile(v,[50,25,75]),5)]
        for k,v in groups.items()))
if __name__=='__main__':generate(Path(sys.argv[1]))
