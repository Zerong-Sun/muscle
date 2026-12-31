# ruff: noqa: E402
from time import perf_counter

START = perf_counter()
import subprocess
import sys
from pathlib import Path

from physical35 import HERE, r

if __name__ == "__main__":
    out = Path(sys.argv[1]).resolve()
    subprocess.run([sys.argv[2], "-B", str(HERE / "physical35.py"), str(out)], check=True)
    r.save(out / "clock.json", dict(elapsed_s=perf_counter() - START))
