"""Archive a compact, auditable assembly extract from a four-wide PME inner loop."""
from pathlib import Path
import re,csv
with open('archive/isa.csv','w') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow('variant periodic_type rsqrt_estimates refinements lookup_loads bytes_per_load pairwise_adds'.split())
    for v in ('ordered','combo','nr1'):
        text=Path(f'asm/{v}.s').read_text()
        for periodic in (1,2,3):
            pos=text.index('calculateBlockIxnImplILi'+str(periodic)+'ELNS_9BlockTypeE0EEEviPfPdRKS1_S8_S8_:')
            start=text.index('frsqrte.',pos)
            end=text.index('cbz\tx20',start) if 'cbz\tx20' in text[start:start+2000] else start+1000
            # FRSQRTS always precedes the optional erfc energy calculation.
            pre=text[start:start+520]
            block=text[pos:start]
            mark=block.rindex('frintm.4s')
            chunk=block[mark:]
            boundary=chunk.index('uzp1.4s') if 'uzp1.4s' in chunk else chunk.index('uzp1.')
            reg=re.search(r'ldr\s+(x\d+), \[x\d+, #232\]',chunk[:boundary])[1]
            widths=re.findall(r'ldr\s+([dq])\d+, \['+reg+r', x\d+\]',chunk[:boundary])
            assert len(widths)==4 and len(set(widths))==1,(v,periodic,widths)
            out.writerow([v,periodic,pre.count('frsqrte.'),pre.count('frsqrts.'),len(widths),16 if widths[0]=='q' else 8,chunk.count('faddp.')])
            if periodic==2:
                Path(f'archive/inner_{v}.txt').write_text(chunk+pre[:pre.rfind('\n')]+'\n')
