"""Archive energy series, memory high-water marks and numerical settings without host paths."""
from pathlib import Path
import re, shutil, sys
dest=Path(sys.argv[1])
dest.mkdir(parents=True,exist_ok=True)
for k in ('gmx2','run2','gmx1','run1','fine','list','buffer'):
    shutil.copyfile(k+'.xvg',dest/(k+'.xvg'))
    raw=Path(k+'.out').read_text()
    perf=re.search(r'(?ms)^ *[0-9.]+ real .*',raw)
    assert perf and 'maximum resident set size' in perf[0],k
    (dest/(k+'.time')).write_text(perf[0])
    if k.startswith('run'):
        shutil.copyfile(k+'.json',dest/(k+'.json'))
    else:
        log=Path(k+'.log').read_text()
        params=re.findall(r'(?m)^ +(?:rlist|nstlist|dt|nsteps|pme-order|fourier\S*|nstcomm|verlet-buffer-tolerance|lincs-\S+) += .*$',log)
        section=log[log.index('      R E A L   C Y C L E'):]
        (dest/(k+'.txt')).write_text('\n'.join(params)+'\n\n'+section)
shutil.copyfile('groups.json',dest/'groups.json')
if Path('sample2.json').is_file():
    shutil.copyfile('sample2.json',dest/'sample2.json')
