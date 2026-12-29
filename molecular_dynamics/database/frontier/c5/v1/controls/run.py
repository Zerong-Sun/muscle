"""One-time freeze, new run, or replay of the C5 hidden-variable controls."""

import argparse
import csv
import json
import platform
import subprocess
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from .sample import ARCHIVE, CONFIG, HERE, digest, sample, write_json
from .score import score

LOCK = HERE / "freeze.json"


def now():
    return datetime.now().astimezone().isoformat()


def inputs():
    return {
        k: digest(HERE / k)
        for k in ("protocol.json", "PROTOCOL.md", "sample.py", "score.py", "run.py")
    }


def check_lock():
    if json.loads(LOCK.read_text())["sources"] != inputs():
        raise ValueError("protocol or code changed")


def execute(out):
    check_lock()
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir(parents=True, exist_ok=False)
    write_json(
        out / "inputs.json",
        dict(
            start=now(),
            freeze_sha256=digest(LOCK),
            python=platform.python_version(),
            numpy=np.__version__,
            platform=platform.platform(),
            protocol=CONFIG,
        ),
    )
    write_json(out / "frozen.json", dict(**sample(out), frozen=now()))
    summary = score(out, out)
    files = {f.name: digest(f) for f in out.iterdir() if f.is_file()}
    write_json(
        out / "manifest.json",
        dict(
            end=now(),
            wall_s=time.perf_counter() - start,
            cpu_s=time.process_time() - cpu,
            gpu_s=0,
            fee=None,
            retries=0,
            bytes_before_manifest=sum((out / k).stat().st_size for k in files),
            files=files,
            failures=[r["case"] for r in summary if not r["passed"]],
        ),
    )


def compare(out, replay):
    with (out / "validation.csv").open() as f, (replay / "validation.csv").open() as g:
        for a, b in zip(csv.DictReader(f), csv.DictReader(g), strict=True):
            if a.keys() != b.keys():
                raise ValueError("different columns")
            for k in a:
                if a[k] != b[k]:
                    np.testing.assert_allclose(float(a[k]), float(b[k]), atol=1e-12, rtol=1e-12)


def verify(out, replay):
    check_lock()
    if digest(LOCK) != json.loads((out / "inputs.json").read_text())["freeze_sha256"]:
        raise ValueError("invalid lock")
    manifest = json.loads((out / "manifest.json").read_text())
    if any(digest(out / k) != v for k, v in manifest["files"].items()):
        raise ValueError("archive checksum mismatch")
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        summary = score(out, dest)
        compare(out, dest)
        if replay:
            other = dest / "replay"
            execute(other)
            if digest(out / "paired.csv") != digest(other / "paired.csv"):
                raise ValueError("replay differs")
            compare(out, other)
            with np.load(out / "draws.npz") as a, np.load(other / "draws.npz") as b:
                if set(a) != set(b):
                    raise ValueError("missing array")
                for k in a:
                    np.testing.assert_array_equal(a[k], b[k])
    print({r["case"]: r["decision"] for r in summary})
    if not all(r["passed"] for r in summary):
        raise ValueError("control failure")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--freeze", action="store_true")
    mode.add_argument("--out", type=Path)
    parser.add_argument("--replay", action="store_true")
    options = parser.parse_args()
    if options.freeze:
        git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True)
        write_json(LOCK, dict(frozen=now(), git_base=git.stdout.strip(), sources=inputs()))
    else:
        if options.out:
            execute(options.out)
        verify(options.out or ARCHIVE, options.replay)
