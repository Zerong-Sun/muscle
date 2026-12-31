"""Time cold processes and preserve an immutable record of the V7 run."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter


def run():
    t = perf_counter()
    out = Path(os.environ["OUT"])
    out.mkdir(parents=True, exist_ok=False)
    here = Path(__file__).resolve().parent
    files = [
        "run.py",
        "common.py",
        "generate.py",
        "gpu.py",
        "PROTOCOL.md",
        "protocol.sha256",
        "../../internal/system_md.py",
        "../../internal/data/1kwgA03.pdb",
        "../../internal/data/1kwgA03.bonds",
    ]
    sources = {f: hashlib.sha256((here / f).read_bytes()).hexdigest() for f in files}
    times = {}
    for py, script in [(sys.executable, "generate.py"), (os.environ["P"], "gpu.py")]:
        s = perf_counter()
        subprocess.run([py, "-B", str(here / script)], check=True)
        times[script] = perf_counter() - s
    times["total"] = perf_counter() - t
    with (out / "wall.json").open("x") as handle:
        json.dump(
            dict(
                sources=sources,
                times=times,
                python=sys.version,
                md_hash=hashlib.sha256((out / "md.json").read_bytes()).hexdigest(),
            ),
            handle,
            indent=2,
        )


if __name__ == "__main__":
    run()
