"""Recompute decisions and replay the independent ensembles in a private C2 folder."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import analyze as a
import engine as e
import numpy as np
from budget import campaign


def compare(expected, actual, omit=()):
    if len(expected) != len(actual):
        raise ValueError("row count mismatch")
    for i, (old, new) in enumerate(zip(expected, actual, strict=True)):
        if list(old) != list(new):
            raise ValueError("columns changed")
        for k, v in new.items():
            if k in omit or old[k] == str(v):
                continue
            if not isinstance(v, (float, np.floating)):
                raise ValueError(f"row {i} {k} changed")
            np.testing.assert_allclose(
                float(old[k]), v, rtol=1e-11, atol=1e-12, err_msg=f"row {i} {k}", equal_nan=False
            )


def verify_budget():
    root = campaign.OUT
    info = json.loads((root / "manifest.json").read_text())
    for base, files in ((campaign.HERE, info["source"]), (root, info["files"])):
        for name, checksum in files.items():
            if not e.matches(base / name, checksum):
                raise ValueError("budget file changed " + name)
    names = {campaign.ext.NAMES[k]: k for k in campaign.ARMS}
    for filename in ("grid.csv", "confirm.csv"):
        rows = a.read(root / filename)
        for row in rows:
            arm = names[row["method"]]
            n = int(row["slots"])
            seed = int(row["seed"])
            path = root / f"{arm}-{n}-{seed}.parquet"
            tbl = a.pq.read_table(path, use_threads=False)
            data = {k: np.array(v) for k, v in tbl.to_pydict().items()}
            fresh = campaign.decision(data, arm, n, seed)
            compare([{k: row[k] for k in fresh}], [fresh])
            if path.name == "0-24-2026123004.parquet":
                assert e.digest(path) == e.digest(campaign.HERE / "failed-first-export" / path.name)
    print("Verified C2-003 all timing gates", flush=True)


def verify():
    e.check_plan()
    for folder in ("extension", "budget"):
        name = e.HERE / folder
        if e.digest(name / "PROTOCOL.md") != (name / "PROTOCOL.sha256").read_text().split()[0]:
            raise ValueError("protocol changed")
    for n in (1, 2):
        root = a.BASE / f"C2-00{n}"
        path = root / "analysis"
        meta = json.loads((path / "manifest.json").read_text())
        if not e.matches(e.HERE / "analyze.py", meta["code"]):
            raise ValueError("analysis code changed")
        for name, checksum in meta["outputs"].items():
            if e.digest(path / name) != checksum:
                raise ValueError("analysis file changed " + name)
        result = a.summarize(root, n)
        if n == 1:
            result["trace_checks"] = a.traces(root)
            compare(a.read(root / "truth.csv"), [e.truth(h) for h in e.HEIGHTS])
        for key, rows in result.items():
            compare(a.read(path / (key + ".csv")), rows)
        print("Verified C2-00" + str(n), "inputs, statistics and decisions", flush=True)
    verify_budget()


def full():
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    with tempfile.TemporaryDirectory(dir=e.HERE) as temp:
        for n, script in ((1, "run.py"), (2, "extension/run.py")):
            target = Path(temp) / f"C2-00{n}"
            subprocess.run(
                [sys.executable, "-B", str(e.HERE / script), "--out", str(target)],
                check=True,
                env=env,
            )
            base = a.BASE / target.name
            a.source_check(target, n)
            fresh = a.read(target / "runs.csv")
            for row in fresh:
                for k in (
                    "weight",
                    "flux",
                    "early",
                    "late",
                    "end_ess",
                    "origin_ess",
                    "observed_drift",
                    "bin_error",
                    "mass_error",
                    "expected_error",
                    "count_error",
                ):
                    if k in row:
                        row[k] = float(row[k])
            compare(a.read(base / "runs.csv"), fresh, ("cpu_s", "wall_s"))
            for old in sorted(base.glob("*.parquet")):
                left = a.cols(old)
                right = a.cols(target / old.name)
                if left.keys() != right.keys():
                    raise ValueError("columns changed")
                for k, v in left.items():
                    if v.dtype.kind == "f":
                        np.testing.assert_allclose(
                            v, right[k], rtol=1e-12, atol=1e-15, equal_nan=False
                        )
                    else:
                        np.testing.assert_array_equal(v, right[k])
            print("Replayed", target.name, "all campaigns and all ledgers", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    opt = parser.parse_args()
    verify()
    if opt.full:
        full()
