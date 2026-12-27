"""Eight counterbalanced rounds, one process at a time. No instrumentation."""
import csv,json,os,subprocess,sys,time
from pathlib import Path
task=Path(__file__).resolve().parents[2]/'ordered/src/md.py'
labels='ordered scalar simd wide stream scratch reuse block'.split()
with open('archive/bench.csv','w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('round slot label wall_s loop_s init_s rss_bytes footprint_bytes instructions cycles'.split())
    for rep in range(8):
        seq=[labels[(k+rep)%8] for k in (0,1,7,2,6,3,5,4)]
        for slot,label in enumerate(seq):
            tag=f'time_{label}_{rep}'
            env=dict(os.environ,OPENMM_PLUGIN_DIR=str(Path(label).resolve()),OPENMM_CPU_THREADS='4')
            t=time.perf_counter()
            r=subprocess.run(['/usr/bin/time','-l',sys.executable,task,tag,'101','500','250','4'],
                             env=env,check=True,capture_output=True,text=True)
            wall=time.perf_counter()-t
            def metric(key):
                return int(next(row.split()[0] for row in r.stderr.splitlines() if key in row))
            info=json.loads(Path(f'archive/{tag}.json').read_text())
            w.writerow([rep,slot,label,round(wall,6),round(info['loop_s'],6),round(info['init_s'],6),
                        *map(metric,['maximum resident set size','peak memory footprint','instructions retired','cycles elapsed'])])
            out.flush()
        base=Path(f'archive/time_ordered_{rep}.csv').read_bytes()
        for target in labels:
            assert base==Path(f'archive/time_{target}_{rep}.csv').read_bytes()
