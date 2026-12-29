"""Validate the archived probes and summarize fixed-frame screening decisions."""
import csv
from pathlib import Path
from statistics import mean
import math
import sys


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main(folder):
    archive = Path(__file__).resolve().parent
    pme = rows(folder/'pme.csv')
    pairs = rows(folder/'pairs.csv')
    assert len(pme) == len({x['arm'] for x in pme}) == 55
    assert len(pairs) == 54 and len(rows(folder/'reference.csv')) == 2
    assert len(rows(folder/'rounding.csv')) == 6
    for name in ('pme','sweep','pairs'):
        old = rows(archive/'initial'/f'{name}.csv')
        current = pairs if name == 'pairs' else pme
        for r in old:
            assert r in current, (name, r)
    base = pme[0]
    keys = ['relative_L2','worst_frame_L2','max_component','sd_dU','max_abs_dU']
    assert base['arm'] == 'base' and pme[-2]['arm'] == 'tight' and pme[-1]['arm'] == 'check'
    assert float(pme[-1]['relative_L2']) < float(base['relative_L2'])/40
    for r in pme:
        assert all(math.isfinite(float(v)) for k, v in r.items() if k != 'arm')
    for cut in (1., .95, .9, .85, .8, .65):
        group = [r for r in pairs if float(r['q_cut_nm']) == cut]
        assert len(group) == 9
        assert {(int(r['seed']), int(r['step'])) for r in group} == {
            (i, j) for i in (101, 202, 303) for j in (1, 250, 500)}
        q, lj, union = [mean(int(r[k]) for r in group) for k in ('q_pairs','lj_pairs','union_pairs')]
        assert q <= union <= q+lj
        if cut == 1.:
            total = q
        print(f'{cut:.2f} nm, Q {q:.0f}, LJ {lj:.0f}, union {union:.0f}, reduction {1-union/total:.2%}')
    candidates = [r for r in pme[1:-2] if float(r['q_cut_nm']) < 1]
    for ks in [keys[:1], keys[:3], keys]:
        good = [r['arm'] for r in candidates if all(float(r[k]) <= float(base[k]) for k in ks)]
        print(', '.join(ks), len(good), 'of', len(candidates), good)


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent)
