from pathlib import Path
import json,os,sys,subprocess,csv,time
task=Path(__file__).with_name('md.py')
configs={'indexed':('indexed',0,.25),'strict':('prune',0,.25),'thin':('prune',0,.16),
         'dual':('prune',.07,.25),'shells':('shells',0,.25)}
if len(sys.argv)>1: configs={k:configs[k] for k in sys.argv[1:]}
labels=list(configs)
with open('archive/bench.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['round','label','wall_s','loop_s','init_s','max_rss_bytes'])
    for rep in range(len(labels)):
        order=labels[rep:]+labels[:rep]
        for label in order:
            folder,inner,outer=configs[label]
            tag=f'short_{label}_{rep}'
            env=dict(os.environ,OPENMM_PLUGIN_DIR=str(Path(folder).resolve()),NB_OUTER=str(outer),NB_INNER=str(inner))
            t=time.perf_counter()
            r=subprocess.run(['/usr/bin/time','-l',sys.executable,task,tag,'0','500','50','2'],env=env,check=True,capture_output=True,text=True)
            wall=time.perf_counter()-t
            rss=int(next(row.split()[0] for row in r.stderr.splitlines() if 'maximum resident set size' in row))
            info=json.loads(Path(f'archive/{tag}.json').read_text())
            w.writerow([rep,label,round(wall,6),round(info['loop_s'],6),round(info['init_s'],6),rss])
            f.flush()
