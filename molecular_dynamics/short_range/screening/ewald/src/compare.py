from pathlib import Path
import csv
for stem in ('audit','verify'):
    def get(v):
        with open(f'archive/{stem}_{v}.csv') as f:return list(csv.DictReader(f))
    a=get('hybrid')
    assert len(a)==(100 if stem=='audit' else 5)
    for x,y,z in zip(a,get('ratio'),get('joint'),strict=True):
        if stem=='audit':
            assert x['force_sha256']==y['force_sha256'] and x['energy_sha256']==z['energy_sha256']
        else:
            assert all(x[k]==y[k] for k in ('x_sha256','v_sha256','f_sha256','kinetic'))
