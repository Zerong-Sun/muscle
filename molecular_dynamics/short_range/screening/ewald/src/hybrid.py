"""Reuse the rational force and the squared polynomial potential bit for bit."""
from pathlib import Path
import sys
f=Path('ratio_math.h').read_text()
g=Path('joint_math.h').read_text()
p='static inline float32x4_t potential_'
hybrid=(f[:f.index(p)]+g[g.index(p):]).replace('scale_ratio','scale_hybrid').replace('potential_joint','potential_hybrid')
Path('hybrid_math.h').write_text(hybrid)
if '--math-only' in sys.argv:sys.exit()
r=Path('ratio.h').read_text()
assert r.count(f)==1
r=r.replace(f,hybrid).replace('scale_ratio','scale_hybrid').replace('potential_ratio','potential_hybrid')
assert r.count('scale_hybrid')==3 and r.count('potential_hybrid')==3
Path('hybrid.h').write_text(r)
