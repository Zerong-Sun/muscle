"""Parse Apple clang assembly of the actual four-wide force-only loop, including backedges."""
import re,csv
from pathlib import Path
from fit import variants
def analyze(v,n):
    text=Path('asm/'+v+'.s').read_text()
    rows=text.split('calculateBlockIxnImplILi'+str(n)+'ELNS_9BlockTypeE0EEEviPfPdRKS1_S8_S8_:')[1].split('.cfi_endproc')[0].splitlines()
    start=[i for i,s in enumerate(rows) if 'frsqrte.' in s]
    i=start[-1]
    lo=max(k for k in range(i) if rows[k].startswith('LBB'))
    j=next(k for k in range(i,len(rows)) if re.search(r'^\s+(cbz|cbnz|b.ne|b.eq)\s',rows[k]))
    loop=rows[lo:j+1]
    if len(start)==1:
        assert 'cbz' in rows[j]
        target=rows[j].split(', ')[-1]+':'
        k=next(k for k,x in enumerate(rows) if x.startswith(target))
        assert k<lo and 'b.eq' in rows[lo-1]
        loop+=rows[k:lo]
    else:
        assert len(start)==2 and 'b.ne' in rows[j] and rows[lo].startswith(rows[j].split()[-1]+':')
    s='\n'.join(loop)+'\n'
    assert s.count('frsqrts.')==2 and s.count('faddp.')==3
    loads=len(re.findall(r'ldr\s+d\d+, \[x\d+, x\d+\]',s))
    assert loads==(4 if v in ('combo','tabledual') else 0),(n,v,loads)
    spill=sum(map(int,re.findall(r'(\d+)-byte Folded Reload',s)))
    store=sum(map(int,re.findall(r'(\d+)-byte Folded Spill',s)))
    ops=[x.split(';')[0].strip() for x in loop if x.startswith('\t') and x.split(';')[0].strip() and not x.lstrip().startswith('.')]
    if n==2:Path('archive/loop_'+v+'.txt').write_text(s)
    return [v,n,len(ops),s.count('fmla.'),s.count('fdiv.'),s.count('fmul.'),loads,8*loads,spill,store]
with open('archive/isa.csv','w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('variant pbc instructions fmla fdiv fmul table_loads table_B reload_B spill_B'.split())
    for v in ['combo',*variants]+(['hybrid'] if Path('asm/hybrid.s').exists() else []):
        for n in [1,2,3]:w.writerow(analyze(v,n))
