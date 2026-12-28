"""End-to-end trials, no profiler. One process per configuration and seed."""
import csv
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'src'))
from bench import run

base = 'wg128-narrow-dual-wide-center-motion-rank'
stage = sys.argv[1]
offset, names, steps = {
    'paired': (3, ['', '-far8'], 5000),
    'wide': (11, ['', '-far8wide'], 5000),
    'retry': (19, ['', '-far8'], 5000),
}[stage]
folder = Path(stage)
folder.mkdir()
orders = [0, 1]*4
random.Random(34022+offset).shuffle(orders)
with open(stage+'.csv', 'x') as f:
    w = csv.writer(f)
    w.writerow('round order seed variant steps wall_s loop_s init_s rss_MiB'.split())
    for i, reverse in enumerate([0]+orders, -1):
        seed = (offset+max(i, 0))*101
        for j, suffix in enumerate(names[::-1] if reverse else names):
            name = base+suffix
            n = steps if i >= 0 else 250
            row = [i, j, seed, name, n, *run(name, f'{stage}/r{i}_{name}', n, seed=seed)]
            w.writerow(row)
            f.flush()
            print(*row, flush=True)
