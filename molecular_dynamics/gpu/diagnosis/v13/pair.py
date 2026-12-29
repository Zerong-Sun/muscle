"""Measure the actual dual-cutoff pair expression, separately from reciprocal PME."""
from pathlib import Path
import os
import subprocess
import sys
import numpy as np
from trials import config, HERE
from patch import ALPHAS


def isolated(arm):
    # Use the previous V6 two-charge fixture. Only change the grid, alpha,
    # scan points and the assertion about where the electrostatic term vanishes.
    q=1. if arm=='V12_split' else .9
    src=(HERE.parent/'src/split_pair.py').read_text()
    if q!=1:
        alpha=ALPHAS[int(arm.startswith('B'))]
        src=src.replace('3.12341327434, 42, 40, 36', f'{alpha}, 54, 50, 45')
        src=src.replace('if r >= 1.:','if r >= .9:')
    out=Path('two_'+arm+'.py')
    out.write_text(src)
    # setPositions may trigger molecule sorting, the two ions keep their logical IDs.
    import importlib
    fixture=importlib.import_module(out.stem)
    fixture.RADII=np.unique(np.r_[np.arange(128,2048)*2.**-11, q-2.**-20, q+2.**-20,1.])
    fixture.single('scan_'+arm)


if __name__=='__main__':
    if len(sys.argv)>1:
        isolated(sys.argv[1])
    else:
        for arm in ('V12_split','A-normal','B-normal'):
            e=config(arm)
            if arm!='V12_split':
                e['OPENMM_PLUGIN_DIR']=str(Path('pair').resolve())
            subprocess.run([sys.executable,__file__,arm],check=True,env=e)
