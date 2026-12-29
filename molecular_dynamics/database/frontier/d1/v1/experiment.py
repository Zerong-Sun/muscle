"""D1. Use a fresh directory for every run. Verification never writes into an archive."""

import argparse
import json
import platform
import subprocess
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

from .panel import ARCHIVE, BASE, HERE, INT, OBS, ROOT, check, curate, dump, sha


def now():
    return datetime.now().astimezone().isoformat()


def hashes(folder):
    return {p.name: sha(p) for p in sorted(folder.iterdir()) if p.is_file()}


def inputs():
    from ...a2.v1 import sources

    paths = [
        HERE / f
        for f in (
            "model.py",
            "train.py",
            "score.py",
            "panel.py",
            "experiment.py",
            "protocol.md",
            "classification.csv",
            "plm/features.npz",
            "plm/manifest.json",
        )
    ]
    paths += [
        BASE / "internal/assess.py",
        BASE / "a2/v1/sources.py",
        ARCHIVE,
        OBS,
        INT / "controls.csv",
        INT / "costs.csv",
        INT / "allocation.csv",
        *sources.inputs(),
    ]
    return {str(p.relative_to(ROOT)): sha(p) for p in sorted(set(paths))}


def fit(out):
    from .train import train

    out.mkdir(exist_ok=False, parents=True)
    t, c = perf_counter(), process_time()
    start = now()
    src = inputs()
    curate(out)
    cut = perf_counter()
    train(out)
    check(ROOT, src)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True)
    dump(
        out / "freeze.json",
        dict(
            start=start,
            frozen=now(),
            base_commit=head.stdout.strip() or None,
            code_and_inputs=src,
            files=hashes(out),
            python=platform.python_version(),
            platform=platform.platform(),
            numpy=np.__version__,
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
            prepare_wall_s=cut - t,
        ),
    )


def score(out):
    from .score import evaluate

    t, c = perf_counter(), process_time()
    meta = json.loads((out / "freeze.json").read_text())
    check(ROOT, meta["code_and_inputs"])
    evaluate(out, out / "results")
    dump(
        out / "receipt.json",
        dict(
            freeze_sha256=sha(out / "freeze.json"),
            scores=hashes(out / "results"),
            completed=now(),
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
            bytes_before_receipt=sum(p.stat().st_size for p in out.rglob("*") if p.is_file()),
        ),
    )


def verify(out):
    from .score import evaluate

    proof = json.loads((out / "receipt.json").read_text())
    check(out, {"freeze.json": proof["freeze_sha256"]})
    check(out / "results", proof["scores"])
    meta = json.loads((out / "freeze.json").read_text())
    check(ROOT, meta["code_and_inputs"])
    with TemporaryDirectory() as td:
        tmp = Path(td) / "results"
        evaluate(out, tmp)
        if hashes(tmp) != proof["scores"]:
            raise ValueError("scoring drift: check locked Python and NumPy versions")
    print("Verified frozen inputs, predictions, ledger and all score tables.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["fit", "score", "verify", "run"])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.command in ("fit", "run"):
        fit(args.out)
    if args.command in ("score", "run"):
        score(args.out)
    if args.command == "verify":
        verify(args.out)
