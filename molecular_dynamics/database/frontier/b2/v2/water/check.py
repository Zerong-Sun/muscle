"""Independent negative controls and frozen-file verification for water/."""

import json
from pathlib import Path

import numpy as np
import score
from run import DEFAULT, HERE, STRIDE, N, digest, inputs, source


def test_rotation():
    a = inputs()[0][0]
    x, ca = source(a)
    base = x[ca]
    moved = base[:, [1, 2, 0]] + np.array((1.0, 2.0, 3.0))
    assert score.displacement(base, moved) < 1e-10
    assert score.displacement(base, -moved) > 0.1
    assert not score.changed(base, moved, score.interior(len(ca))).any()


def test_same_group():
    # Use a real frozen starting structure only. All subsequent frames here are synthetic controls.
    cases, _ = inputs()
    control = cases[0]
    case = cases[1]
    assert case["domain"] == control["domain"]
    x, ca = source(control)
    a = x[ca]
    y, ca = source(case)
    b = y[ca]
    count = 2 + N // STRIDE
    paths = {}
    for c, pos in [(control, a), (case, b)]:
        for rep in (1, 2):
            paths[c["key"], rep] = (np.tile(pos, (count, 1, 1)), np.ones(count, bool))

    def tail():
        return score.summarize_case(case, a, paths, [])[-1]

    assert tail()["same_group"] == tail()["all_samples"] == 1
    p, ok = paths[case["key"], 2]
    p[-1] = a
    assert tail()["same_group"] == 0 and tail()["loss"] == "md"
    p[-1] = b
    p[1] = a
    assert tail()["loss"] == "relaxation" and tail()["same_tail_group"] == 1
    p[1] = b
    p[4] = a
    assert tail()["all_samples"] == 0 and tail()["same_group"] == 1
    ok[2] = False
    assert tail()["same_group"] == 0 and tail()["loss"] == "integrity"
    del paths[case["key"], 1]
    assert tail()["error"] == "missing_replica"
    # Two pairs sharing one residue are insufficient even if both are retained.
    assert not score.group(np.array([[3, 3], [10, 11]]), np.ones(2, bool))


def test_pairs():
    # Matched controls cannot be counted as 17 additional trajectories.
    records = score.analyze(DEFAULT)
    rows = records["runs"]
    assert len({row["run"] for row in rows}) == 44
    scores = records["scores"]
    final = [row for row in scores if row["step"] == N]
    assert len(final) == 22 and sum(row["kind"] == "A" for row in final) == 5
    pairs = records["pairs"]
    assert len({(r["key"], r["i"], r["j"]) for r in pairs}) == len(pairs)
    for r in final:
        if r["kind"] == "A" or r["error"]:
            continue
        attached = [p for p in pairs if p["key"] == r["key"]]
        assert sum(p["kept"] for p in attached) == r["kept_pairs"]
        assert len(attached) == r["monitored_pairs"]
        assert all(
            p["hydrated"] >= p["relaxed"] >= p["kept"] >= p["every_sample"] for p in attached
        )
        assert r["all_samples"] <= r["same_group"] <= r["relaxed_group"]


def verify_hashes():
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        expected, relative = line.split("  ", 1)
        assert digest(HERE / relative) == expected, relative
    for row in json.loads((DEFAULT / "plan.json").read_text())["source"]:
        assert not Path(row).is_absolute()


if __name__ == "__main__":
    test_rotation()
    test_same_group()
    test_pairs()
    verify_hashes()
    print("Rotation, endpoint, recovery, geometry, shared controls and hash checks passed.")
