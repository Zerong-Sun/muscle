"""Balanced process timing. Keep altered-arithmetic variants out of the identical-energy assertion."""
from pathlib import Path
import csv,os,json,sys,time,subprocess
task=Path(__file__).resolve().parents[2]/'ordered/src/md.py'
def run(suite,labels,steps,order):
    with open('archive/'+suite+'.csv','w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('round slot label steps wall_s loop_s init_s rss_bytes footprint_bytes instructions cycles'.split())
        for i,seq in enumerate(order):
            for pos,j in enumerate(seq):
                v=labels[j];tag=f'{suite}_{v}_{i}'
                env=dict(os.environ,OPENMM_CPU_THREADS='4',OPENMM_PLUGIN_DIR=str(Path(v).resolve()))
                t=time.perf_counter()
                r=subprocess.run(['/usr/bin/time','-l',sys.executable,task,tag,'101',str(steps),'250','4'],env=env,check=True,capture_output=True,text=True)
                wall=time.perf_counter()-t
                meta=json.loads(Path(f'archive/{tag}.json').read_text())
                def metric(k):return int(next(row.split()[0] for row in r.stderr.splitlines() if k in row))
                w.writerow([i,pos,v,steps,round(wall,6),round(meta['loop_s'],6),round(meta['init_s'],6),*[metric(k) for k in ('maximum resident set size','peak memory footprint','instructions retired','cycles elapsed')]])
                out.flush()
            ref=Path(f'archive/{suite}_ordered_{i}.csv').read_bytes()
            for v in labels:
                if v not in ('nr1','nr1only'):assert Path(f'archive/{suite}_{v}_{i}.csv').read_bytes()==ref
            if 'nr1only' in labels:
                assert Path(f'archive/{suite}_nr1_{i}.csv').read_bytes()==Path(f'archive/{suite}_nr1only_{i}.csv').read_bytes()
run('bench','ordered sum load lj combo nr1 nr1only unroll spec mask'.split(),500,[[(i+j)%10 for j in (0,1,9,2,8,3,7,4,6,5)] for i in range(10)])
run('confirm',['ordered','combo','inline'],1500,[[0,1,2],[1,2,0],[2,0,1],[2,1,0],[0,2,1],[1,0,2]])
