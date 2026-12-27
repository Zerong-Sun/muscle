"""Sanitize macOS sample and malloc_history reports, retaining module-level evidence."""
import collections
import csv
import re
import sys
from pathlib import Path

out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
# Match function names, never type names in argument lists (e.g. gmx_pme_t*).
rules=[
 ('PME', r'PmeAtomComm|PmeGrid|pme_|pmegrid|_pme|PmeReciprocal|pocketfft|fftw|fft5d|3dfft|libOpenMMPME|SplineCoefficients'),
 ('neighbors', r'Pairlist|PairList|NeighborList|makeClusterList|GridSet::|Grid::|pairlist|VoxelIndex'),
 ('constraints', r'Constraint|SETTLE|CCMA|Shake|Lincs|lincs|settle|constr_'),
 ('nonbonded', r'nbnxn|Nbnxm|Nonbonded|nonbonded|make_tables|VerletBuffer|EwaldTable'),
 ('bonded',r'ListedForces|bonded_thread|HarmonicBond|HarmonicAngle|TorsionForce|BondForce|bondeds'),
 ('state_update',r'VerletDynamics|IntegrateVerlet|t_state::|StatePropagator|Update::|ForceBuffers|atoms2md|distributeState|PlatformData::PlatformData'),
 ('domain',r'dd_partition|UpdateGroups|dd_make|init_domain_decomposition|DomainDecomposition'),
 ('other_engine',r'libOpenMM|libgromacs|OpenMM::|gmx::')]
def allocation(line):
    hit=re.match(r'(\d+) calls? for (\d+) bytes?: (.+)',line)
    if not hit:return
    frames=hit[3].split(' | ')
    # Only malloc-zone calls. Do not count mmap, thread stacks or reserved VM.
    if '_malloc_zone_' not in frames[-1]:return
    symbols=[]
    for x in frames:
        m=re.search(r'\((libgromacs[^)]*|libOpenMM[^)]*|libfftw[^)]*)\) (.*)',x)
        if m:
            symbols.append(m[1].split('.')[0]+' '+m[2].split('(')[0])
    stack=' | '.join(symbols)
    for label,pattern in rules:
        match=re.search(pattern,stack,re.I if label!='other_engine' else 0)
        if match:return label,match[0],int(hit[1]),int(hit[2])
    return 'runtime_other','other',int(hit[1]),int(hit[2])

def allocs():
    with (out/'heap.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['engine','category','symbol_match','blocks','live_bytes'])
        for key in ['gmx','omm']:
            rows=collections.defaultdict(collections.Counter)
            for line in open(key+'.alloc'):
                result=allocation(line)
                if result:
                    label,symbol,n,b=result
                    rows[label,symbol].update(blocks=n,bytes=b)
            for (cat,sym),c in sorted(rows.items()):
                w.writerow([key,cat,sym,c['blocks'],c['bytes']])

def sample():
    # Each parent's inclusive count less all direct children gives exclusive samples.
    lines=Path('omm.sample').read_text().split('Call graph:\n')[1].splitlines()
    nodes=[]
    path=[]
    for l in lines:
        match=re.match(r'^([ +!:|]*)(\d+) (.*)',l)
        if not match:break
        indent=len(match[1])
        symbol=match[3].split('  (in ')[0].split('(')[0]
        if symbol.startswith('Thread_'):
            if nodes:break
            symbol='main'
        while path and indent<=nodes[path[-1]][0]:path.pop()
        n=int(match[2])
        if path:nodes[path[-1]][1]-=n
        nodes.append([indent,n,symbol,[nodes[k][2] for k in path]+[symbol]])
        path.append(len(nodes)-1)
    paths=collections.Counter()
    for indent,n,sym,frames in nodes:
        assert n>=0,(sym,n)
        if n:
            trace='>'.join(f.split('<')[0][:95] for f in frames if 'OpenMM::' in f or f.startswith('_wrap_'))
            paths[trace or 'other']+=n
    with (out/'main_stack.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['samples','openmm_stack'])
        w.writerows((n,key) for key,n in paths.most_common())
if __name__=='__main__':
    allocs()
    sample()
