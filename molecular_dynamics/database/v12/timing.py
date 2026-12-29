"""Validate all raw runs and report paired medians with bootstrap intervals."""
from collections import Counter
from pathlib import Path
import csv
import io
import itertools
import json
import sys
import zipfile
import numpy as np


def summarize(folder):
    with (folder/'gpu.csv').open() as f:
        runs = list(csv.DictReader(f))
    assert len(runs) == 39
    arms = ('stock','V12','grid')
    sample = {}
    with zipfile.ZipFile(folder/'raw.zip') as z:
        src = z.read('normal.py')
        assert src.replace(b',42,40,36)', b',54,50,45)') == z.read('fine.py') != src
        for r in runs:
            i, arm = int(r['round']),r['arm']
            tag = f'run{i}_{arm}'
            meta = json.loads(z.read(tag+'.json'))
            assert meta['props']['DeviceName']=='Apple M2 Pro'
            assert meta['props']['UseCpuPme']=='false' and meta['props']['Precision']=='single'
            assert meta['steps']==int(r['steps'])==(250 if i<0 else 5000)
            assert meta['seed']==int(r['seed'])==29123+101*i
            assert meta['variant']==('wg128-narrow-dual-wide-center-motion-rank-fp7-close' if arm=='V12' else 'stock')
            assert meta['loop_s']==float(r['loop_s']) < float(r['wall_s'])
            energy = np.loadtxt(io.BytesIO(z.read(tag+'.csv')), delimiter=',', skiprows=1)
            assert np.isfinite(energy).all() and np.array_equal(energy[:,0], np.arange(0,meta['steps']+1,250))
            sample[i,arm] = r
    orders = [tuple(r['arm'] for r in runs if int(r['round'])==i) for i in range(12)]
    assert Counter(orders)==Counter(list(itertools.permutations(arms))*2)
    rng = np.random.default_rng(2912)
    indices = rng.integers(12, size=(20000,12))
    w = csv.writer(sys.stdout, lineterminator='\n')
    w.writerow(['arm','metric','n','stock_median_s','test_median_s','paired_change_pct','lo_pct','hi_pct','wins'])
    for arm in arms[1:]:
        for metric in ('wall_s','loop_s'):
            a,b = [np.array([float(sample[i,k][metric]) for i in range(12)]) for k in ('stock',arm)]
            delta = (b/a-1)*100
            lo,hi = np.percentile(np.median(delta[indices],axis=1), [2.5,97.5])
            w.writerow([arm,metric,len(a),np.median(a),np.median(b),np.median(delta),lo,hi,int((b<a).sum())])


if __name__ == '__main__':
    summarize(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent)
