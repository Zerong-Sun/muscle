"""Extract exclusive, symbol-level samples, removing personal file names, addresses and process ids."""
from pathlib import Path
import re,sys,csv,collections
nodes=[]; path=[]; tid=0
for line in Path(sys.argv[1]).read_text().split('Call graph:\n')[1].splitlines():
    m=re.match(r'^([ +!:|]*)(\d+) (.*)',line)
    if not m:break
    indent,n=len(m[1]),int(m[2])
    name=m[3].split('  (in ')[0].split('<')[0].split('(')[0]
    if name.startswith('Thread_'):tid+=1
    while path and indent<=nodes[path[-1]][0]:path.pop()
    if path:nodes[path[-1]][1]-=n
    inside=name=='gmx::nbnxmKernelSimd' or bool(path and nodes[path[-1]][3])
    nodes.append([indent,n,name,inside,tid])
    path.append(len(nodes)-1)
counts=collections.Counter()
for indent,n,name,inside,thread in nodes:
    assert n>=0
    if n:counts[thread,name if inside else 'outside']+=n
with open(sys.argv[2],'w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['thread','exclusive_symbol','samples'])
    for (thread,sym),n in sorted(counts.items()):w.writerow([thread,sym,n])
