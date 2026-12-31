"""Order previously unused, newly classified CATH 4.4 controls only."""
from catalog import *
root=Path(sys.argv[1])
old={r['pdb'] for r in table(HERE/'catalog.csv')}
seen={r['family'] for r in table(B/'v9/results/2027-01-01/analysis/exposed.csv')}
rows=[r for r in menu(root) if r['pdb'] not in old and r['family'] not in seen]
write(HERE/'supplement.csv',rows)
print(Counter(r['kind'] for r in rows))
for p in [root/'entries.idx',root/'cath.txt',HERE/'supplement.csv']:print(p.name,digest(p))
