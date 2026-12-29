"""Offline replay, including the v1 controls. No network or fresh MD required."""

import argparse
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from release import ARCHIVE, BATCHES, HERE, STAMP, V1, check, read, rows, run


def compare(a, b, names):
    for name in names:
        if name.endswith(".npz"):
            with np.load(a / name) as u, np.load(b / name) as v:
                check(u.files == v.files, name)
                for key in u.files:
                    np.testing.assert_allclose(u[key], v[key], atol=1e-10, rtol=1e-9)
        else:
            check(run.digest(a / name) == run.digest(b / name), name)


def manifest(file):
    for line in file.read_text().splitlines():
        h, p = line.split("  ", 1)
        check(run.digest(HERE / p) == h, p)


def verify(out, physical):
    for key in ("external/precheck.sha256", "local/before_test.sha256", "LOCK.sha256"):
        manifest(HERE / key)
    files = read(ARCHIVE / "audit.json")
    check(run.digest(HERE / "release.py") == files["code"], "release")
    for key, h in files["outputs"].items():
        check(run.digest(ARCHIVE / key) == h, key)
    phys = HERE / "physical" / STAMP
    audit = read(phys / "B1-PHY-review/audit.json")
    for key, h in audit["sources"].items():
        check(run.digest(HERE.parents[1] / key) == h, key)
    for key, h in audit["outputs"].items():
        check(run.digest(phys / "B1-PHY-review" / key) == h, key)
    env = os.environ.copy()
    env.update(
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    def stage(*args, exe=sys.executable):
        print("Running", *args, flush=True)
        subprocess.run([exe, "-B", *args], cwd=HERE, env=env, check=True)

    stage("../v1/verify.py")
    stage("../v1/handoff.py", out / "handoff")
    compare(V1 / STAMP / "05-handoff", out / "handoff", ["crosswalk.csv"])
    stage("../v1/check_release.py")
    stage("-m", "unittest", "discover", "-s", "../v1", "-p", "test*.py")
    stage("intervals/verify_ci.py", "--replay")
    for f in [
        "intervals/test_interval.py",
        "replicas/test_replica.py",
        "intake/test_intake.py",
        "transfer/test_transfer.py",
        "test_release.py",
    ]:
        stage(f)
    for group, cmd in [("external", "panels.py"), ("site", "local/evaluate.py")]:
        stage(cmd, out / group)
        compare(
            BATCHES[group],
            out / group,
            [
                "events.csv",
                "lifetimes.csv",
                "states.json",
                "variants.csv",
                "splits.csv",
                "projections.npz",
                "summary.csv",
            ],
        )
    stage("release.py", out / "index")
    compare(ARCHIVE, out / "index", [p for p in files["outputs"] if p != "costs.csv"])
    if physical:
        stage("physical/test_score.py", exe=physical)
        stage("physical/score.py", phys / "B1-PHY-01", out / "short", exe=physical)
        compare(phys / "B1-PHY-review", out / "short", audit["outputs"])
        stage("physical/rotation/check.py", out / "rotate", exe=physical)
        compare(
            HERE / "physical/rotation" / STAMP / "01",
            out / "rotate",
            ["frames.csv", "decisions.csv"],
        )

        def metrics(folder):
            return [
                {k: v for k, v in row.items() if k not in ("cpu_s", "wall_s")}
                for row in rows(folder / "summary.csv")
            ]

        check(
            metrics(HERE / "physical/rotation" / STAMP / "01") == metrics(out / "rotate"),
            "rotation summary",
        )
        stage("physical/rotation/test_rotation.py", exe=physical)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--physical-python",
        help="MDTraj, NumPy and SciPy interpreter for recomputing v2 physical features",
    )
    args = parser.parse_args()
    start = time.perf_counter()
    with tempfile.TemporaryDirectory() as out:
        verify(Path(out), args.physical_python)
    print(
        "PASS",
        "including physical replay" if args.physical_python else "physical archive hash only",
        round(time.perf_counter() - start, 3),
        "s",
    )
