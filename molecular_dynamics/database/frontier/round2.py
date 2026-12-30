"""Round two: immutable production artifacts and independent scoring or replay."""

import importlib
import json
import platform
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from study import BASE, ROOT, digest, read, record

TRACKS = ["d2", "d3", "d4", "e2", "e3", "e4"]


def hashes(paths):
    return {str(p.relative_to(ROOT)): digest(p) for p in sorted(paths)}


def manifest(out):
    return {p.name: digest(p) for p in sorted(out.iterdir()) if p.is_file()}


def replay(mod, out):
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        mod.predict(tmp)
        mod.score(tmp)
        assert set(manifest(tmp)) == set(manifest(out)) - {
            "freeze.json",
            "receipt.json",
        }
        for p in tmp.iterdir():
            if p.suffix != ".csv":
                assert digest(p) == digest(out / p.name), p
                continue
            for x, y in zip(read(p), read(out / p.name), strict=True):
                assert x.keys() == y.keys()
                for k in x:
                    if k not in {
                        "wall_s",
                        "cpu_s",
                        "worker_s",
                        "encode_s",
                        "decode_s",
                        "elapsed_s",
                        "fit_s",
                        "shared_prepare_s",
                        "runtime_s",
                    } and not k.startswith("timing_"):
                        assert x[k] == y[k], (p, k, x[k], y[k])


def run(t, stage, tag):
    assert t in TRACKS and tag.isalnum() and sys.flags.optimize == 0
    src = BASE / t / "v2"
    out = src / "results/2026-12-30" / tag
    mod = importlib.import_module(t + ".v2.run")
    code = hashes(
        [
            *src.glob("*.py"),
            src / "PLAN.md",
            BASE / "study.py",
            BASE / "round2.py",
            *getattr(mod, "EXTRA", []),
        ]
    )
    freeze = out / "freeze.json"
    receipt = out / "receipt.json"

    def execute(fn):
        wall, cpu = time.perf_counter(), time.process_time()
        inputs = fn(out)
        return {
            "inputs": hashes(inputs),
            "files": manifest(out),
            "wall_s": time.perf_counter() - wall,
            "cpu_s": time.process_time() - cpu,
        }

    if stage == "predict":
        out.mkdir(parents=True, exist_ok=False)
        record(
            freeze,
            dict(
                code=code,
                python=platform.python_version(),
                numpy=np.__version__,
                host=platform.machine(),
                **execute(mod.predict),
            ),
        )
        return
    lock = json.loads(freeze.read_text())
    assert lock["code"] == code and all(
        digest(ROOT / k) == v for k, v in lock["inputs"].items()
    )
    assert all(digest(out / k) == v for k, v in lock["files"].items())
    if stage == "score":
        assert set(manifest(out)) == set(lock["files"]) | {"freeze.json"}
        record(receipt, execute(mod.score))
        return
    audit = json.loads(receipt.read_text())
    assert manifest(out) == {**audit["files"], "receipt.json": digest(receipt)}
    assert all(digest(ROOT / k) == v for k, v in audit["inputs"].items())
    assert stage in ["verify", "repeat"]
    mod.check(out)
    if stage == "repeat":
        replay(mod, out)
    print(t, tag, stage, "PASS", flush=True)


if __name__ == "__main__":
    for track in TRACKS if sys.argv[1] == "all" else [sys.argv[1]]:
        run(track, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "r03")
