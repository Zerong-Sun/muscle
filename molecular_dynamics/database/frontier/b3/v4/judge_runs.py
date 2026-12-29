"""Separate post-freeze interpreter. Keep the v1 evaluation and nomination logic intact."""

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from stage import OLD, PANELS, make, sha

CODE = """
from pathlib import Path
import sys
from evaluate import score
from diagnostic import analyze
from frontier import export
sys.path.append(sys.argv[2])
run,panel=Path(sys.argv[1]),Path(sys.argv[3])
score(run,panel,run/'scores',sys.argv[4],sys.argv[5])
analyze(run,panel,run/'diagnostic')
export(run,panel,run/'frontier.csv')
"""


def judge(panel, method, run, receipt, seal):
    panel = PANELS[panel]
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        make(t, method)
        for f in ["readback.py", "evaluate.py", "frontier.py", "diagnostic.py"]:
            shutil.copyfile(OLD / f, t / f)
        env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME")}
        env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                CODE,
                str(run.resolve()),
                str(panel.parent),
                str(panel),
                receipt,
                seal,
            ],
            cwd=t,
            env=env,
            check=True,
        )
        print(run.name, "scored", receipt, flush=True)


def collect(folder, panels, methods):
    return {f"{p}-{m}": sha(folder / f"{p}-{m}" / "freeze.json") for p in panels for m in methods}
