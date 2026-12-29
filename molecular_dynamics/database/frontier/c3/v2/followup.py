"""Descriptive post-freeze checks. Never read holdouts or modify the released kernel."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from blind import observed
from design import ARCHIVE, GRID, HERE

from archive import save_json, sha, table, timer


def read(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def refined_choice(risk, grid):
    # Keep search penalty and BIC-style penalty fixed at the original values.
    score = np.stack(
        [
            risk.profile(i, grid) - (risk.n - 1) * np.log(len(t))
            for i, (t, _, _) in enumerate(risk.records)
        ]
    )
    penalty = 2 * np.log(len(GRID))
    shared = score.sum(0) - penalty
    local = np.array([score[risk.states == s].sum(0) - penalty for s in range(risk.n)])
    if max(shared.max(), local.max()) <= 0:
        return "constant", np.zeros(risk.n)
    if np.maximum(0, local.max(1)).sum() > shared.max():
        return "by_state", np.where(local.max(1) > 0, grid[local.argmax(1)], 0.0)
    return "shared", np.full(risk.n, grid[shared.argmax()])


def resolution(out):
    # Re-evaluate all packets, not just the ones where the coarse grid split too often.
    tasks = json.loads((ARCHIVE / "tasks.json").read_text())
    results = {}
    for key, task in tasks.items():
        with timer(out, "grid_check", key):
            risk = observed(ARCHIVE / "train" / f"{key}.npz", task)
            base = refined_choice(risk, GRID)
            with np.load(ARCHIVE / "predictions" / f"{key}_learned.npz") as pred:
                assert base[0] == str(pred["kind"])
                np.testing.assert_array_equal(
                    base[1], np.unique(pred["cuts"].reshape(risk.n, -1), axis=1).ravel()
                )
            results[key] = base, refined_choice(risk, np.arange(100, 9901) / 1000)
    private = json.loads((ARCHIVE / "private.json").read_text())
    rows = []
    for key, (base, fine) in results.items():
        info = private[key]
        for s, t in enumerate(info["truth"]):
            rows.append(
                dict(
                    id=key,
                    system=info["case"],
                    repeat=info["repeat"],
                    state=s,
                    truth=t or None,
                    original_kind=base[0],
                    original=base[1][s] or None,
                    fine_kind=fine[0],
                    fine=fine[1][s] or None,
                )
            )
    table(out / "resolution.csv", rows)


def handoff(out):
    root = HERE.parents[1]
    date = "2026-12-29"
    a = root / f"a2/v1/results/{date}/run-01/records.parquet"
    b = root / f"b1/v1/results/{date}/05-handoff"
    c = root / f"b3/v1/results/{date}/combined/handoff.csv"
    release = json.loads((b / "release.json").read_text())
    assert sha(a) == release["records_sha256"]
    flags = read(b / "crosswalk.csv")
    assert release["matched_cases"] == len(flags)
    assert all(r["b1_valid_time"] == "False" and r["c3_release_time"] != "True" for r in flags)
    assert sum(int(r["a2_records"]) for r in flags) == release["split"]["regression"]
    search = read(c)
    assert all(r["valid_time"] == "False" for r in search)
    save_json(
        out / "handoff.json",
        dict(
            source_sha256={
                str(p.relative_to(root)): sha(p)
                for p in (a, b / "release.json", b / "crosswalk.csv", c)
            },
            b1_conditions=len(flags),
            b1_eligible=0,
            b3_cases=len(search),
            b3_nominations=sum(int(r["nominated"]) for r in search),
            b3_eligible=0,
            valid_physical_time=False,
        ),
    )


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True, exist_ok=False)
    resolution(dest)
    with timer(dest, "handoff"):
        handoff(dest)
