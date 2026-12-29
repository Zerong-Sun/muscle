"""One-command offline audit of E1 v1 and v2. NumPy is the only nonstandard dependency."""

import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def manifest():
    files = sorted(
        p
        for p in ROOT.rglob("*")
        if p.is_file()
        and p != ROOT / "SHA256SUMS"
        and not p.name.startswith(".")
        and "__pycache__" not in p.parts
    )
    return "".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ROOT)}\n" for p in files
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions during verification")
    data = (ROOT / "SHA256SUMS").read_text()
    for line in data.splitlines():
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch: {name}")
    print("v2 files", len(data.splitlines()), flush=True)
    for args in [
        ["../v1/check.py"],
        ["../v1/test_replay.py"],
        ["test_replay.py"],
        ["-m", "stats.verify"],
        ["sync/audit.py"],
        ["neighbor/archive.py"],
        ["sweep/test_sweep.py"],
        ["sweep/archive.py", "--guard", "results/2026-12-29/E1/exclusive/K02.jsonl"],
        ["report.py"],
    ]:
        subprocess.run([sys.executable, "-B", *args], cwd=ROOT, check=True)
    print("E1 v1 and v2 passed the offline audit.")


if __name__ == "__main__":
    verify()
