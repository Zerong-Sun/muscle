"""Collect only completed runs and parse process counters. Long wall times include any pauses."""
import csv,json,shutil,subprocess,sys
from pathlib import Path
src=Path(__file__).resolve().parent
d=Path(sys.argv[1])
d.mkdir(parents=True,exist_ok=True)
a=Path('archive')
for name in ['bench.csv','order_fixed.csv','order_ordered.csv']:
    shutil.copyfile(a/name,d/name)
for p in a.glob('time_*.csv'):
    shutil.copyfile(p,d/p.name)
with (d/'long_runs.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('label seed steps interval threads deterministic openmm loop_s time_tool_real_s time_tool_user_s time_tool_sys_s time_tool_rss_bytes time_tool_footprint_bytes time_tool_instructions time_tool_cycles'.split())
    for v in ('fixed','ordered'):
        t=f'ns_{v}_101'
        info=json.loads((a/(t+'.json')).read_text())
        shutil.copyfile(v+'.log',d/(t+'.log'))
        shutil.copyfile(a/(t+'.json'),d/(t+'.json'))
        lines=Path(v+'.log').read_text().splitlines()
        def metric(k):return int(next(row.split()[0] for row in lines if k in row))
        times=next(row.split()[::2] for row in lines if ' real ' in row and ' user ' in row)
        assert info['variant']==v and len(times)==3
        w.writerow([v,*[info[k] for k in ('seed','steps','interval','threads','deterministic','openmm','loop_s')],*times,
                    *map(metric,['maximum resident set size','peak memory footprint','instructions retired','cycles elapsed'])])
        shutil.copyfile(a/(t+'.csv'),d/(t+'.csv'))
        for seed in (202,303):
            for threads in (1,4):
                name=f'verify_{v}_{seed}_{threads}.csv'
                shutil.copyfile(a/name,d/name)
subprocess.run([sys.executable,src/'report.py',d],check=True)
subprocess.run([sys.executable,src/"plot.py",d],check=True)
