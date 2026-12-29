"""Check the archived run in place, optionally replay it in a fresh temporary tree."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from develop import develop
from freeze import freeze
from protocol import ARMS, LAGS, N_TEST, N_TRAIN, N_UNKNOWN, REPEATS, SYSTEMS, contexts
from score import check_freeze, score
from storage import ARCHIVE, sha


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def check(out):
    check_freeze(out)
    hashes = json.loads((out / "manifest.json").read_text())
    assert set(hashes) == {p.name for p in out.iterdir()} - {"manifest.json"}
    for name, digest in hashes.items():
        assert sha(out / name) == digest, name
    kernel = json.loads((out / "kernel.json").read_text())
    assert kernel["freeze"] == sha(out / "freeze.json")
    assert kernel["valid_physical_time"] is False
    assert len(read(out / "trials.csv")) == len(SYSTEMS) * len(ARMS) * REPEATS
    assert all(r["status"] == "ok" for r in read(out / "costs.csv"))
    scores = read(out / "scores.csv")
    for case, n in SYSTEMS.items():
        c = len(contexts(n))
        with np.load(out / f"{case}_train.npz") as train:
            assert train["known"].shape == (REPEATS, c, N_TRAIN + N_UNKNOWN)
            assert (train["known"].sum(-1) == N_TRAIN).all()
        with np.load(out / f"{case}_heldout.npz") as held:
            assert held["snapshots"].shape == (REPEATS, c * N_TEST, len(LAGS))
            assert (held["wait"] > 0).all()
            assert np.isfinite(held["hit"]).all()
        published = kernel["systems"][case]
        for name, arm in published["models"].items():
            checks = [r for r in scores if r["model"] == name and r["system"] == case]
            failures = [r["metric"] for r in checks if float(r["upper95"]) > float(r["limit"])]
            assert failures == arm["failed"]
            assert ("rates" in arm) == (not failures)
            assert ("exit" in arm) == (arm["mode"] == "exit_only")
            assert "exit_tv" not in failures or arm["mode"] == "abstain"
            if name == "fast":
                assert arm["mode"] != "joint"
        assert published["models"][published["default"]]["mode"] == "joint"
    print(f"OK: {len(hashes)} archived files, {len(scores)} gates")


def replay():
    with TemporaryDirectory() as temp:
        dev = Path(temp) / "dev"
        develop(dev)
        assert sha(dev / "noise.csv") == sha(ARCHIVE.parent / "dev-001/noise.csv")
        target = Path(temp) / "test"
        freeze(target)
        score(target)
        check(target)
        for path in sorted(ARCHIVE.iterdir()):
            other = target / path.name
            if path.suffix == ".npz":
                with np.load(path) as a, np.load(other) as b:
                    assert set(a.files) == set(b.files)
                    for key in a.files:
                        np.testing.assert_array_equal(a[key], b[key], err_msg=f"{path.name}/{key}")
            elif path.name == "kernel.json":
                left, right = (json.loads(p.read_text()) for p in (path, other))
                # The freeze digest includes machine and Git revision.
                left.pop("freeze")
                right.pop("freeze")
                assert left == right
            elif path.name not in {"costs.csv", "manifest.json", "freeze.json", "environment.json"}:
                assert sha(path) == sha(other), path.name
        print("OK: all arrays, score tables, development noise and released kernels reproduced")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    check(ARCHIVE)
    if args.replay:
        replay()
