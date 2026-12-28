"""Offline OpenCL queue analysis. Run in results/v1 or scratch."""
from pathlib import Path
import csv, gzip, json, statistics as st
from collections import defaultdict,Counter
def writer(name,cols):
    f=open(name+'.csv','w')
    w=csv.writer(f);w.writerow(cols.split())
    return w
def lines(name):
    p=Path(name+'.log')
    with (open(p) if p.exists() else gzip.open(str(p)+'.gz','rt')) as f:
        for line in f:
            if line[:2] in ('E,','B,','R,','T,'):yield line.strip().split(',')
groups={
'direct':'computeNonbonded',
'neighbor':'findBlockBounds computeSortKeys sortShortList sortBoxData findBlocksWithInteractions',
'PME_index':'findAtomGridIndex computeRange assignElementsToBuckets computeBucketPositions copyDataToBuckets sortBuckets',
'PME_spread':'gridSpreadCharge finishSpreadCharge',
'PME_fft':'VkFFT_main',
'PME_mesh':'reciprocalConvolution gridEvaluateEnergy',
'PME_gather':'gridInterpolateForce',
'bonded':'computeBondedForces',
'buffer':'clearFourBuffers reduceForces clearBuffer',
'Verlet':'integrateVerletPart1 integrateVerletPart2',
'constraint':'applySettleToPositions applyShakeToPositions',
'COM':'calcCenterOfMassMomentum removeCenterOfMassMomentum',
'query':'computeKineticEnergy timeShiftVelocities reduceEnergy applySettleToVelocities applyShakeToVelocities'}
keys={k:g for g,l in groups.items() for k in l.split()}
kernel=writer('kernel','variant kernel module count ticks mean_us median_us total_ms us_step share_pct')
module=writer('module','variant module count ms us_step share_pct')
clocks=writer('clocks','variant n event_count span_ticks loop_s inferred_ns_tick ns_tick span_s kernel_s coverage_pct')
memory=writer('memory','variant width mean_tiles max_tiles list_capacity list_alloc_B pairs index_B pos_param_B atomic_payload_B rebuilds calls list_write_B_per_call')
arrays=writer('arrays','variant action name calls sum_bytes last_bytes')
for path in sorted(Path().glob('events_*.json')):
    tag=path.stem
    v=tag[7:]
    meta=json.loads(path.read_text());n=meta['steps']
    lines0=list(lines(tag))
    events=[p for p in lines0 if p[0]=='E']
    events=events[next(i for i,e in enumerate(events) if e[1]=='calcCenterOfMassMomentum'):]
    assert all(p[6]=='0' for p in events) and len(set(p[7] for p in events))==1
    span=int(events[-1][3])-int(events[0][2])
    num,den=json.loads(Path("system.json").read_text())["timebase"]; ns=num/den
    inferred=meta['loop_s']*1e9/span
    t=defaultdict(list); g=defaultdict(list)
    for _,name,a,b,*_ in events:
        diff=int(b)-int(a)
        assert diff>=0
        t[name].append(diff);g[keys.get(name,'other')].append(diff)
    assert len(t['integrateVerletPart1'])==n
    total=sum(map(sum,t.values()))
    clocks.writerow([v,n,len(events),span,meta['loop_s'],inferred,ns,span*ns/1e9,total*ns/1e9,100*total/span])
    for k,d in sorted(t.items(),key=lambda p:-sum(p[1])):
        kernel.writerow([v,k,keys.get(k,'other'),len(d),sum(d),st.mean(d)*ns/1e3,st.median(d)*ns/1e3,sum(d)*ns/1e6,sum(d)*ns/1e3/n,sum(d)*100/total])
    for k,d in sorted(g.items(),key=lambda p:-sum(p[1])):
        module.writerow([v,k,len(d),sum(d)*ns/1e6,sum(d)*ns/1e3/n,sum(d)*100/total])
    buf=defaultdict(list)
    for row in lines0:
        if row[0]=='B':
            buf[tuple(row[1:3])].append(int(row[3]))
    for (a,k),bb in sorted(buf.items()):arrays.writerow([v,a,k,len(bb),sum(bb),bb[-1]])
    # Exclude initialization. Includes four additional energy queries.
    diag=list(lines('flags_'+v))
    calls=len(t['computeNonbonded'])
    tiles=[tuple(map(int,p[1:])) for p in diag if p[0]=='T'][-calls:]
    flags=[int(p[1]) for p in diag if p[0]=='R'][-calls:]
    assert len(flags)==len(tiles)==calls and all(c<=cap and exc==468 for c,cap,exc,_ in tiles)
    counts=[p[0] for p in tiles]; mean=st.mean(counts)
    width=2 if 'narrow' in v else 4
    capacity=tiles[-1][1]
    assert buf['alloc','interactingAtoms'][-1]==capacity*32*width
    # 278 diagonal tiles have one endpoint per lane, remaining tiles have two.
    endpoints=32*(2*(mean+468)-278)
    idx=(8 if "-round" in v else 4)+32*width
    memory.writerow([v,width,mean,max(counts),capacity,idx*capacity,(mean+468)*1024,idx*mean,endpoints*24,endpoints*24,sum(flags),calls,idx*sum(x*f for x,f in zip(counts,flags))/calls])
