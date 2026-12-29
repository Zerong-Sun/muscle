"""Counterbalanced five- and three-way held-out comparisons. Profiles run separately."""
from collections import Counter
from pathlib import Path
import subprocess
import sys
from trials import SRC, run, bench_rounds

MAIN = ['V12','V12_split','B-normal_split']
EXTRA = ['V12_hilbert','stock']
PROFILE = ['V12','V12_split','B-normal_split','B-normal','full','V12_hilbert']


def plans(arms):
    n=len(arms)
    assert n in (3,5)
    first=[0,1,4,2,3] if n==5 else [0,1,2]
    orders=[]
    for i in range(n):
        row=[arms[(i+k)%n] for k in first]
        orders.extend([row,row[::-1]])
    assert all(Counter(x[i] for x in orders)==Counter(arms*2) for i in range(n))
    pairs=Counter(p for row in orders for p in zip(row,row[1:]))
    assert len(pairs)==n*(n-1) and set(pairs.values())=={2}
    return orders


def profile():
    for arm in PROFILE:
        for mode in ['events','flags']:
            run(arm, mode+'_'+arm,1000,101,mode)
    # All arms use narrow 16-bit neighbor IDs.
    source=(SRC/'profile.py').read_text()
    assert "width=2 if 'narrow' in v else 4" in source
    Path('profile.py').write_text(source.replace("width=2 if 'narrow' in v else 4","width=2"))
    subprocess.run([sys.executable,'profile.py'],check=True)


if __name__=='__main__':
    bench_rounds('confirm',MAIN+EXTRA,5000,10,37133,plans(MAIN+EXTRA))
    bench_rounds('extend',MAIN,10000,6,40071,plans(MAIN))
    profile()
