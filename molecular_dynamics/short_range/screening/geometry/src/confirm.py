"""5 ps confirmation, all six permutations of the three variants."""
import csv,json,os,subprocess,sys,time
from pathlib import Path
task=Path(__file__).resolve().parents[2]/'ordered/src/md.py'
labels='ordered scratch plain'.split()
with open('archive/confirm.csv','w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('round slot label wall_s loop_s init_s rss_bytes footprint_bytes instructions cycles'.split())
    for rep in range(6):
        seq=labels[rep%3:]+labels[:rep%3]
        if rep>=3:seq.reverse()
        for slot,label in enumerate(seq):
            tag=f'longer_{label}_{rep}'
            env=dict(os.environ,OPENMM_PLUGIN_DIR=str(Path(label).resolve()),OPENMM_CPU_THREADS='4')
            t=time.perf_counter()
            r=subprocess.run(['/usr/bin/time','-l',sys.executable,task,tag,'101','2500','250','4'],
                             env=env,check=True,capture_output=True,text=True)
            wall=time.perf_counter()-t
            def metric(key):
                return int(next(row.split()[0] for row in r.stderr.splitlines() if key in row))
            info=json.loads(Path(f'archive/{tag}.json').read_text())
            w.writerow([rep,slot,label,round(wall,6),round(info['loop_s'],6),round(info['init_s'],6),
                        *map(metric,['maximum resident set size','peak memory footprint','instructions retired','cycles elapsed'])])
            out.flush()
        base=Path(f'archive/longer_ordered_{rep}.csv').read_bytes()
        for target in labels:
            assert base==Path(f'archive/longer_{target}_{rep}.csv').read_bytes()
