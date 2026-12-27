"""Independent enumeration using actual device list and coordinates."""
import csv,subprocess,sys
from pathlib import Path
from bench import env,src
with open('tiles.csv','w') as f:
    w=csv.writer(f)
    w.writerow('variant call tile_count exclusion_tiles sentinels in_radius valid_pairs missed duplicate duplicate_slots'.split())
    for v in sys.argv[1:] or ['rebuild','box','thin','wg128-narrow','wg128-narrow-dual','wg128-narrow-dual-wide']:
        e=env(v);e['OPENMM_PLUGIN_DIR']=str(Path('list').resolve())
        p=subprocess.run([sys.executable,str(src/'run.py'),'list/'+v,'101','250','250'],env=e,stderr=subprocess.PIPE,text=True)
        if p.returncode:raise RuntimeError(p.stderr)
        data=[list(map(int,r.split(',')[1:])) for r in p.stderr.splitlines() if r.startswith('LIST,')]
        assert len(data)==6
        for row in data:
            w.writerow([v,*row])
            assert not any(row[-3:]),row
