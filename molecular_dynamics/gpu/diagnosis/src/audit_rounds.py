"""Capture real masks after list reconstruction; audit switches on identical inputs."""
from pathlib import Path
import csv
import sys
import subprocess

import numpy as np

from bench_rounds import BASE, NAMES
from bench import env, src
from split_pair import single

here = Path(__file__).resolve().parent


def audit_masks():
    with open('rounds.csv','x') as out:
        w = csv.writer(out)
        w.writerow('variant seed call rebuild tiles far busy far_busy true_far_busy wrong unguarded escaped hits short_hits mixed_far_hits step'.split())
        for name in NAMES[3:]:
            for seed in (101,202):
                e = env(name)
                e.update(AUDIT_ROUNDS='1', OPENMM_PLUGIN_DIR=str(Path('list').resolve()))
                p = subprocess.run([sys.executable, src/'run.py', 'list/check_'+name+str(seed),
                                    str(seed),'250','250'],env=e,check=True,text=True,capture_output=True)
                rows = [list(map(int,r.split(',')[1:])) for r in p.stderr.splitlines() if r.startswith('ROUNDS,')]
                assert len(rows)==129
                for r in rows:
                    w.writerow([name,seed,*r])
                out.flush()
                print(name,seed,np.sum(rows,axis=0),flush=True)
                assert not any(any(r[7:10]) for r in rows)


def audit_pairs():
    for name in NAMES:
        for sweep in ('pair','history'):
            subprocess.run([sys.executable, __file__,sweep,name],env=env(name),check=True)


if __name__=='__main__':
    if len(sys.argv)>1:
        mode, name = sys.argv[1:]
        if mode in ('history','trace'):
            import split_pair
            # A .019 nm displacement budget per 12 Da particle. Approach
            # the safety boundary from both sides with exactly representable radii.
            split_pair.RADII = 0.5+np.arange(-32,193)*2.**-10
        single(mode+'_'+name)
    else:
        audit_masks()
        audit_pairs()
