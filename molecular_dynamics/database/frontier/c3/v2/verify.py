"""Offline audit and optional fresh replay. Never update the original files."""

import argparse
import csv
import json
import tempfile
from pathlib import Path

import numpy as np
from design import ARCHIVE, ARMS, LIMITS, REPS, TEST
from develop import develop
from judge import choose, inspect, judge
from panel import CASES, TWIN, stage

from archive import sha


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(out):
    tasks, private = inspect(out)
    hashes = json.loads((out / "manifest.json").read_text())
    assert set(hashes) == {str(f.relative_to(out)) for f in out.rglob("*") if f.is_file()} - {
        "manifest.json"
    }
    for name, digest in hashes.items():
        if sha(out / name) != digest:
            raise ValueError(f"changed output: {name}")
    doc = json.loads((out / "kernel.json").read_text())
    assert doc["freeze"] == sha(out / "freeze.json") and doc["valid_physical_time"] is False
    scores = rows(out / "scores.csv")
    checks = len(CASES) * len(ARMS) + 2
    assert len(scores) == checks * (len(LIMITS) - 1)
    assert len(rows(out / "trials.csv")) == checks * REPS
    for name in ("costs", "learning_costs"):
        assert all(x["status"] == "ok" for x in rows(out / f"{name}.csv"))
    for case in CASES + (TWIN,):
        group = doc["systems"][case]
        failures = [
            r["metric"]
            for r in scores
            if r["system"] == case
            and r["model"] == "learned"
            and float(r["upper95"]) > float(r["limit"])
        ]
        assert failures == group["failures"] and choose(failures) == group["mode"]
        assert len(group["trials"]) == REPS
        with np.load(out / "holdout" / f"{case}.npz") as held:
            assert held["wait"].shape == (REPS, len(group["contexts"]) * TEST)
            assert np.all(held["wait"] > 0) and np.isfinite(held["hit"]).all()
        for rep, t in enumerate(group["trials"]):
            key = t["id"]
            assert private[key]["case"] == ("null" if case == TWIN else case)
            assert private[key]["repeat"] == rep
            assert ("rates" in t) == (not failures)
            with np.load(out / "predictions" / f"{key}_learned.npz") as pred:
                for k in ("rates", "cuts", "exit"):
                    if k in t:
                        np.testing.assert_array_equal(t[k], pred[k])
                np.testing.assert_allclose(pred["exit"].sum(1), 1)
                np.testing.assert_allclose(pred["cif"].sum(2) + pred["survival"], 1)
    print("verified", len(hashes), "files,", len(tasks), "training packets,", len(scores), "checks")


def replay():
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        develop(root / "dev")
        assert sha(root / "dev/noise.csv") == sha(ARCHIVE.parent / "dev-002/noise.csv")
        out = root / "test"
        stage(out)
        judge(out)
        verify(out)
        for file in sorted(ARCHIVE.rglob("*")):
            if not file.is_file():
                continue
            other = out / file.relative_to(ARCHIVE)
            if file.suffix == ".npz":
                with np.load(file) as a, np.load(other) as b:
                    assert set(a.files) == set(b.files)
                    for key in a.files:
                        np.testing.assert_array_equal(a[key], b[key], err_msg=str(file))
            elif file.name not in {
                "manifest.json",
                "environment.json",
                "costs.csv",
                "learning_costs.csv",
            }:
                assert sha(file) == sha(other), file.name
        print("Exact replay OK for development, raw arrays, forecasts, scores and release.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    verify(ARCHIVE)
    if parser.parse_args().replay:
        replay()
