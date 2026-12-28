"""Challenge the far-bit guard with two concerted displacements and a periodic image."""
import csv
from pathlib import Path
import subprocess
import sys

import numpy as np

from bench_rounds import NAMES
from bench import env
from split_pair import single

CASES = ('reset', 'build', 'inside', 'escape')


def challenge(ctx, xyz, box):
    for face in (0,1):
        for center in (0.53796,0.53800,0.53801,0.53803,0.53804,0.53808):
            # In the second case the minimum image runs through the x face.
            x = -0.25 if face else 0.
            for stage,move in zip(CASES,(0.,0.,0.01899,0.01905)):
                xyz[0,0] = (x+move)%box
                xyz[512] = [x+(0.65 if stage=='reset' else center)-move,1.,1.]
                ctx.setPositions(xyz)
                state = ctx.getState(forces=True, energy=True, groups={1})
                force = state.getForces(asNumpy=True)._value
                energy = state.getPotentialEnergy()._value
                assert np.isfinite(energy) and np.isfinite(force).all()
                assert not force.sum(axis=0).any()
                print('OBS',face,center,stage,force[0,0].item(),energy,sep=',',flush=True)


def capture():
    records = []
    for name in (NAMES[0],NAMES[1],NAMES[-2],NAMES[-1]):
        e = env(name)
        e.update(TRACE_PAIR='1', OPENMM_PLUGIN_DIR=str(Path('list').resolve()))
        p = subprocess.run([sys.executable,__file__,name],env=e,text=True,capture_output=True)
        if p.returncode:
            raise RuntimeError(p.stderr[-1000:])
        rows = [line.split(',')[1:] for line in p.stdout.splitlines() if line.startswith('OBS,')]
        bits = [line.split(',')[1:] for line in p.stderr.splitlines() if line.startswith('PAIR,')]
        assert len(rows)==48
        if name==NAMES[0]:
            records = [r[:3] for r in rows]
        for i,r in enumerate(rows):
            assert records[i][:3]==r[:3]
            records[i].extend(r[3:])
        if name in NAMES[-2:]:
            assert len(bits)==48,len(bits)
            if name==NAMES[-2]:
                saved=bits
            else:
                assert bits==saved
                for row,bit in zip(records,bits):
                    row.extend(bit)
    with open('stress.csv','x') as f:
        w=csv.writer(f)
        w.writerow('periodic center_nm stage V2_F V2_E wide_F wide_E far_F far_E group_F group_E dx_nm rebuilt rotation far_bit'.split())
        w.writerows(records)


if __name__=='__main__':
    if len(sys.argv)>1:
        single(sys.argv[1], challenge)
    else:
        capture()
