import json

import numpy as np
import pytest

from properties.multienvironment import ROOT, auxiliary, components, macro, run, score


def test_transitive_grouping():
    roots = components(
        [
            ("train", "c", "a", "1", "b"),
            ("test", "d", "x", "1", "y"),
            ("train", "d", "u", "2", "v"),
            ("train", "e", "v", "3", "z"),
        ]
    )
    assert len(set(roots.values())) == 1


def test_panel_then_group():
    rows = [dict(panel=p, group=g) for p, g in [(0, 0), (0, 0), (1, 0), (2, 1)]]
    assert macro(rows, [1, 1, 3, 4]) == 3


def test_crossfit_ignores_held_assays():
    rng = np.random.default_rng(5)
    x = rng.normal(size=(16, 4))
    y = rng.normal(size=(16, 3))
    blocks = np.repeat(np.arange(4), 4)
    test = blocks == 0
    p = auxiliary(x, y, ~test, test, blocks, [0, 1])
    y[test] = np.nan
    np.testing.assert_allclose(p, auxiliary(x, y, ~test, test, blocks, [0, 1]))


def test_swap_and_abstention():
    model = dict(mode="linear", min_ph=2, max_ph=10, radius=0.1, weights=list(range(20)))
    a, b = ["A", "S", 1], ["L", "A", 2]
    p = score(model, a, b, 3, 7)
    q = score(model, b, a, 3, 7)
    assert p["D_celsius"] == -q["D_celsius"]
    assert p["interval"] == [-v for v in reversed(q["interval"])]
    assert score(model, a, ["A", "S", 5], 3, 7)["abstain"]
    assert score(model, a, b, 3, 11)["abstain"]


def test_snapshot_lock(tmp_path):
    bad = tmp_path / "bad"
    bad.write_bytes(b"")
    with pytest.raises(ValueError, match="snapshot"):
        run(bad, tmp_path)


def test_local_replay(tmp_path):
    db = ROOT / "v5/local/properties.duckdb"
    if not db.exists():
        pytest.skip("local snapshot unavailable")
    run(db, tmp_path)
    inventory = json.loads((tmp_path / "inventory.json").read_text())
    rows = json.loads((tmp_path / "heldout.json").read_text())
    assert len(inventory) == 1882
    assert len(rows) == 959
    assert all(r["split"] == "train" and r["D"] == r["g_high"] - r["g_low"] for r in rows)
    assert not {r["group"] for r in rows} & {r["group"] for r in inventory if r["split"] != "train"}
    assert sum(r["same_type"] for r in rows) == 16
    assert all(r["spline"][0] == 0 for r in rows if r["same_type"])
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["thermal"]["groups"] == 11
    assert summary["chemistry"]["transition"]["mean"]["mae"] == pytest.approx(8.73, abs=0.01)
