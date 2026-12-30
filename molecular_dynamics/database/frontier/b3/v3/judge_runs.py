"""Separate post-freeze interpreter. Keep the v1 evaluation and nomination logic intact."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from stage import HERE, OLD, PANELS, make, sha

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


def main(folder, names):
    if names:
        for name in names:
            p, m = name.split("-")
            if p not in ["first", "middle", "last"]:
                raise ValueError("development only")
            judge(
                p,
                m,
                folder / name,
                sha(folder / name / "freeze.json"),
                sha(PANELS[p] / "seal.sha256"),
            )
        return
    protocol = json.loads((HERE / "protocol.json").read_text())
    for name, digest in protocol["files"].items():
        if sha(HERE / name) != digest:
            raise ValueError(name)
    panels = protocol["panels"]
    inputs = collect(folder, panels, protocol["methods"])
    for p, seal in panels.items():
        if sha(PANELS[p] / "seal.sha256") != seal:
            raise ValueError("panel seal")
    lock = folder / "receipts.json"
    with lock.open("x") as f:
        json.dump(
            dict(search=inputs, protocol=sha(HERE / "protocol.json"), panels=panels), f, indent=2
        )
    print("all arms frozen", sha(lock), flush=True)
    for name, receipt in inputs.items():
        p, m = name.split("-")
        judge(p, m, folder / name, receipt, panels[p])


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:])
