"""Offline audit and fresh replay of all four B1 experiments. Does not write to the archive."""

import csv
import json
import math
import tempfile
from pathlib import Path

import numpy as np
import resplit
import run
from reproduce import ARCHIVE, BASE, integrity, rebuild
from run import digest

BATCHES = ("01-dev", "02-controls", "03-md")


def read(p):
    return json.loads(p.read_text())


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def require(flag, name):
    if not flag:
        raise ValueError(f"B1 verification failed: {name}")


def audit():
    integrity()
    require(read(ARCHIVE / "run.json")["protocol"] == digest(BASE / "LOCK.sha256"), "lock")
    for name in BATCHES:
        folder = ARCHIVE / name
        frozen = read(folder / "freeze.json")
        for f, h in frozen["inputs"].items():
            if f != "synthetic_observations":
                require(digest(run.FRONT / f) == h, f)
        for f, h in frozen["files"].items():
            require(digest(folder / f) == h, f)
        if name != "03-md":
            log = read(folder / "scoring.json")
            for f, k in (
                (BASE / "score.py", "code"),
                (folder / "freeze.json", "predictions"),
                (folder / "scores.csv", "scores"),
            ):
                require(digest(f) == log[k], f)
    stress = ARCHIVE / "04-resplit"
    report = read(stress / "log.json")
    require(report["code"] == digest(stress / "resplit.py.txt"), "original split code")
    require(report["source"] == digest(ARCHIVE / "03-md/freeze.json"), "split input")
    for f, h in report["files"].items():
        require(digest(stress / f) == h, f)
    require(all(int(v["exit_code"]) == 0 for v in rows(ARCHIVE / "costs.csv")), "subprocess")
    actual = ARCHIVE / "03-md"
    cases = read(actual / "states.json")["cases"]
    require(len(cases) == 26 and cases[-1]["decision"] == "insufficient_data", "panel")
    require(all(not c[k] for c in cases for k in run.DECLINE), "training flags")
    require(all(c["decision"] == "continuous_only" for c in cases[:-1]), "decision")
    ev = rows(actual / "events.csv")
    require(
        len(ev) == 463
        and sum(e["left_censored"] == "True" for e in ev) == 58
        and sum(e["right_censored"] == "True" for e in ev) == 42,
        "event count",
    )
    with np.load(actual / "projections.npz") as z:
        for (name, ids, x, features), c in zip(run.actual(), cases[:-1], strict=True):
            require(name == c["case"] and c["feature_order"] == features, "feature identity")
            require(ids == c["fit"] + c["held_out"] and len(set(ids)) == 5, "split")
            q = x["geometry"][2:] @ c["model"]["weight"] + c["model"]["offset"]
            np.testing.assert_allclose(q, z[name + "_q"], atol=1e-9)
            for i, rid in enumerate(ids[2:]):
                y = np.full(400, -1)
                for v in (r for r in ev if r["record_id"] == rid):
                    a, b = int(v["start"]), int(v["stop"])
                    label = int(v["state"])
                    oriented = q[i] * (2 * label - 1)
                    require(np.all(oriented[a : a + 3] >= 0.60) and (y[a:b] == -1).all(), rid)
                    require((oriented[a:b] > 0.1).all() and (b == 400 or oriented[b] <= 0.1), rid)
                    require(float(v["duration"]) == min(399, b) - a, rid)
                    y[a:b] = label
                np.testing.assert_array_equal(y, z[name + "_labels"][i])
    scores = rows(ARCHIVE / "02-controls/scores.csv")
    pos = [v for v in scores if v["positive"] == "True"]
    require(
        len(scores) == 40 and len(pos) == 10 and all(v["correct"] == "True" for v in scores),
        "controls",
    )
    require(sum(round(float(v["frame_accuracy"]) * 4800) for v in pos) == 47913, "accuracy")
    require(
        sum(v[f"interval_covers_{i}"] == "True" for v in pos for i in (0, 1)) == 16, "intervals"
    )
    splits = rows(stress / "splits.csv")
    passed = [(v["case"], v["fit"]) for v in splits if v["passes_all"] == "True"]
    require(len(splits) == 250 and passed == [("1kwgA03_348K", "2|4")], "split sensitivity")
    print("Archive OK: 40 controls, 25 conditions, 463 visits, Villin exclusion, 250 splits")


def compare(a, b, name):
    if isinstance(a, dict):
        require(a.keys() == b.keys(), name)
        for k, v in a.items():
            compare(v, b[k], name)
    elif isinstance(a, list):
        for v, w in zip(a, b, strict=True):
            compare(v, w, name)
    elif a != b:
        if isinstance(a, (bool, type(None))) or isinstance(b, (bool, type(None))):
            raise ValueError(name)
        require(math.isclose(float(a), float(b), rel_tol=1e-8, abs_tol=1e-9), name)


def replay(dest):
    rebuild(dest)
    resplit.stress(dest)
    for group in BATCHES:
        old, new = ARCHIVE / group, dest / group
        compare(read(old / "states.json"), read(new / "states.json"), group)
        with np.load(old / "projections.npz") as a, np.load(new / "projections.npz") as b:
            require(a.files == b.files, group)
            for k in a.files:
                np.testing.assert_allclose(a[k], b[k], atol=1e-9, rtol=1e-8)
        if group != "03-md":
            for k in ("key", "truth"):
                require(read(old / "scoring.json")[k] == read(new / "scoring.json")[k], k)
            require(
                read(old / "freeze.json")["inputs"] == read(new / "freeze.json")["inputs"], group
            )
    for path in ARCHIVE.glob("0[1-4]-*/*.csv"):
        if path.name != "costs.csv":
            compare(rows(path), rows(dest / path.relative_to(ARCHIVE)), path.name)
    print(
        "Fresh replay OK: all decisions, fitted projections, labels, events, intervals and scores"
    )


if __name__ == "__main__":
    audit()
    with tempfile.TemporaryDirectory() as work:
        replay(Path(work) / "repeat")
