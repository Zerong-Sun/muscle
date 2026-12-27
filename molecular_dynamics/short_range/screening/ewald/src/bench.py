"""Balanced process timing. Check energy against each variant’s own reference."""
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

                data=Path(f'archive/{tag}.csv')
                if steps==500 or suite=='follow':
                    reference=Path(f'archive/verify_{v}.csv')
                else:
                    long={'tight':'joint','tabledual':'combo'}.get(v,v)
                    reference=(Path(__file__).resolve().parents[2]/'arithmetic/results/v1/ns_combo_101.csv' if long=='combo'
                               else Path(f'archive/ns_{long}_101.csv'))
                with data.open() as f:short=list(csv.DictReader(f))
                with reference.open() as f:ref=list(csv.DictReader(f))
                assert len(short)==1+steps//250
                assert all(all(a[k]==b[k] for k in a) for a,b in zip(short,ref))
def orders(n,repeats):
    seq=[0]+[j for i in range(1,n//2) for j in (i,n-i)]+[n//2]
    # Each order is followed by its reverse, balancing early/late positions.
    return [p for i in range(repeats//2) for p in ([(j+i)%n for j in seq],[(j+i)%n for j in seq[::-1]])]
if __name__=='__main__':
    from fit import variants
    vs=['combo',*variants]
    assert len(vs)==18
    run('bench',vs,500,orders(len(vs),8))
    run('confirm',['combo','tabledual','dual','joint','tight','compact'],1500,orders(6,6))
