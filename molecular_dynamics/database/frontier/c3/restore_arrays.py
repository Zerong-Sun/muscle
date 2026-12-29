"""Recover the C3 synthetic arrays from the frozen scripts and check every archived byte."""

import hashlib
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
JOBS = {
    "v1": {"c3-001": ["freeze.py", "score.py"]},
    "v2": {"c3-002": ["panel.py", "judge.py"]},
    "v3": {"c3-003": ["c3_run.py"], "dose-003": ["c3_dose.py"]},
}


def check(path, expected):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError(f"SHA-256 mismatch: {path}")


def inspect():
    missing = {}
    verified = 0
    for version, jobs in JOBS.items():
        base = HERE / version
        for line in (base / "SHA256SUMS").read_text().splitlines():
            digest, relative = line.split("  ", 1)
            path = base / relative
            if path.suffix == ".npz" and not path.exists():
                root = Path(relative).parts[2]
                if root not in jobs:
                    raise ValueError(f"Unknown array group: {path}")
                missing.setdefault((version, root), {})[path] = digest
            else:
                check(path, digest)
                verified += 1
    print(
        f"Verified {verified} files, missing {sum(map(len, missing.values()))} arrays", flush=True
    )
    return missing


def recover(item):
    (version, root), files = item
    base = HERE / version
    dest = base / "results" / "2026-12-29" / root
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1"
    )
    # Generate in isolation. Preserve the published scores, timing logs and manifests.
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        out = Path(tmp) / root
        for script in JOBS[version][root]:
            print(f"Running {version}/{script}", flush=True)
            subprocess.run(
                [sys.executable, "-B", str(base / script), str(out)], env=env, check=True
            )
        for target, digest in files.items():
            check(out / target.relative_to(dest), digest)
        for target in files:
            target.parent.mkdir(parents=True, exist_ok=True)
            # Same filesystem, atomic creation, no overwrite even if another job ran.
            target.hardlink_to(out / target.relative_to(dest))
    print(f"Restored {len(files)} arrays for {root}", flush=True)


if __name__ == "__main__":
    pending = inspect()
    if pending:
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(recover, pending.items()))
        if inspect():
            raise RuntimeError("Recovery incomplete")
