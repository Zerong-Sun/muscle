"""Run in an empty scratch directory containing the v1 nve2.tpr."""
import csv, os, random, re, subprocess, sys, time
from pathlib import Path
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
rng=random.Random(729)
env={k:v for k,v in os.environ.items() if not k.startswith(('GMX_NBNXN','GMX_DISABLE_SIMD'))}
def invoke(args,extra=None):
    t=time.perf_counter()
    r=subprocess.run(['gmx',*args],env={**env,**(extra or {})},capture_output=True,text=True)
    if r.returncode:raise RuntimeError(r.stderr)
    return time.perf_counter()-t
with (out/'water.csv').open('w') as file:
    writer=None
    cases={'base':[], 'energy':['-energy'], 'full':['-nohalflj'], 'table':['-table'],
           'scalar':['-simd','no','-table'], 'geometric':['-combrule','geometric'],
           'rf':['-coulomb','reaction-field']}
    for rep in range(9):
        for key in rng.sample(list(cases),len(cases)):
            opts=['-simd','4xm','-combrule','lb','-halflj']
            for k in {'scalar':['-simd','4xm'],'geometric':['-combrule','lb'],'full':['-halflj']}.get(key,[]):opts.remove(k)
            Path('probe.csv').unlink(missing_ok=True)
            invoke(['nonbonded-benchmark','-nt','2','-size','2','-time','-warmup','5','-iter','30',
                    '-o','probe.csv',*opts,*cases[key]])
            row=next(csv.DictReader(open('probe.csv')))
            if not writer:
                writer=csv.writer(file,lineterminator='\n')
                writer.writerow(['rep','variant',*row])
            writer.writerow([rep,key,*row.values()])
            file.flush()
with (out/'md.csv').open('w') as file:
    w=csv.writer(file,lineterminator='\n')
    w.writerow('rep variant process_s loop_s force_s pme_s neighbor_s force_calls'.split())
    cases={'analytic':{'GMX_NBNXN_EWALD_ANALYTICAL':'1'}, 'table':{'GMX_NBNXN_EWALD_TABLE':'1'},
           'scalar':{'GMX_DISABLE_SIMD_KERNELS':'1'}}
    for rep in range(4):
        for key in rng.sample(list(cases),len(cases)):
            name=key+str(rep)
            elapsed=invoke(['mdrun','-s','nve2.tpr','-nsteps','500','-ntmpi','1','-ntomp','2',
                            '-pin','off','-noconfout','-deffnm',name],cases[key])
            log=Path(name+'.log').read_text()
            def timer(k):
                return re.search(r'^ '+k+r' +1 +2 +(\d+) +([.\d]+)',log,re.M)
            w.writerow([rep,key,round(elapsed,6),re.search(r'Time: +[.\d]+ +([.\d]+)',log)[1],
                        *[timer(k)[2] for k in ('Force','PME mesh','Neighbor search')],timer('Force')[1]])
            file.flush()
            if rep==0:
                (out/(key+'.txt')).write_text('\n'.join(x for x in log.splitlines() if
                   re.search(r'^Using .*short-range kernels|^Using .*combination rule|^ (NxN|NB=|Computing:|Force |PME mesh|Neighbor search)|^ +Time:',x))+'\n')
