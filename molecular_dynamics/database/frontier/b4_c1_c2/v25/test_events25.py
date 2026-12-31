"""Causal extraction, disjoint-replica audit and direct event sampler tests."""

import csv
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest


def isolated():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        for name in ("events25", "run25", "decomposition25", "inspect24"):
            sys.modules.pop(name, None)
        import decomposition25
        import events25
        import inspect24
        import run25

        return events25, run25, decomposition25, inspect24


e, run, dec, inspect = isolated()
OUT = e.HERE / "results"


def read(name):
    with (OUT / name).open() as f:
        return list(csv.DictReader(f))


def test_train_only_selection_and_models():
    for path, _ in e.sources():
        x = e.load_refs(path.stem)
        x[2:] = np.nan
        pairs = e.choose(path.stem, x[:2])
        for mode in ("core", "history"):
            model = e.fit(path.stem, x[:2], pairs, mode=mode)
            file = path.stem + ("_history" if mode == "history" else "")
            assert model == json.loads((OUT / f"{file}.json").read_text())
            assert all(r["replica"] in (0, 1) and r["start"] <= 299 for r in model["library"])
            with pytest.raises(ValueError):
                e.fit(path.stem, x[:2], pairs, replicas=(0, 2))
            with pytest.raises(ValueError):
                e.choose(path.stem, x)
    assert e.load_model()["rates"]["1"]["events"] == 0
    assert e.load_model()["rates"]["1"]["exposure"] == 594


def test_initial_and_final_censor_ties_and_pending_frame():
    d = np.full((150, 3), 0.7)
    d[5:] = 0.8
    d[19:] = 0.9
    d[27:] = 0.7
    d[26] = [0.7, 0.9, 0.7]
    episodes, rows = e.trajectory(d, 3, "history")
    assert [(r["unknown"], r["event"], r["mark"]) for r in episodes] == [
        (True, True, 3),
        (False, True, 1),
        (False, False, None),
    ]
    assert [(r["start"], r["stop"]) for r in episodes] == [(1, 20), (20, 28), (28, 149)]
    assert [r["start"] for r in rows] == [9, 29, 39, 49]
    assert rows[0]["jumps"] == [[11, 3], [19, 1]]
    assert rows[0]["unknown"] and rows[0]["observed"] == 8
    assert e.trajectory(d, 3, "core")[1][0]["start"] == 29
    assert not e.trajectory(np.full_like(d, 0.8), 1)[1]


@pytest.mark.parametrize("mode", ["core", "history"])
def test_prefix_features_do_not_require_future(mode):
    x = e.load_refs(e.DOMAIN)[2:]
    m = json.loads(
        (OUT / ("1gcyA02.json" if mode == "core" else "1gcyA02_history.json")).read_text()
    )
    kernel = e.Kernel(m)
    for i, z in enumerate(x):
        _, rows = e.trajectory(e.distances(z, m["pairs"]), i + 2, mode)
        by_start = {r["start"]: r for r in rows}
        for t in e.TIMES:
            causal = e.query_history(m, z[: t + 1], spacing_ns=1)
            if t not in by_start:
                assert causal is None
                continue
            record = by_start[t]
            assert causal == {k: record[k] for k in causal}
            np.testing.assert_array_equal(kernel.forecast(causal), kernel.forecast(record))
    with pytest.raises(ValueError):
        e.query_history(m, x[0], spacing_ns=0.0001)


def test_direct_renewal_first_time_and_multijump_identity():
    m = e.load_model()
    q = m["rates"]["1"]["hazard"]
    p = e.renewal(m, 1)
    np.testing.assert_allclose(p[12], (1 - q) ** 99)
    np.testing.assert_allclose(p[:4].sum(), 1 - (1 - q) ** 24)
    np.testing.assert_allclose(p[:8].sum(), 1 - (1 - q) ** 49)
    assert p[13] > p[12] and p[14] > 0 and p[15] > 1 - p[12]
    k = e.Kernel(m)
    rng = np.random.default_rng(33)
    sample = k.sampler(m["library"][0])
    for _ in range(1000):
        jumps = sample(rng)
        assert all(0 < t <= 100 and mark in range(4) for t, mark in jumps)
        assert all(np.diff([0] + [t for t, _ in jumps]) >= 2)


def test_scenario_rejects_short_clock_and_missing_support():
    k = e.Kernel(e.load_model())
    ca = np.zeros((56, 3))
    for value, state in ((0.7, "closed"), (0.8, "middle"), (0.85, "open")):
        ca[50, 0] = value
        p = e.predict_ca(k, ca)
        assert p["state"] == state and not p["supported"]
        if state == "middle":
            assert p["p_switch"] is None and p["channel_prob"] is None
        else:
            assert p["p_switch"] == pytest.approx(sum(p["channel_prob"]))
            if state == "closed":
                assert p["status"] == "no_matching_history"
    with pytest.raises(ValueError):
        e.predict_ca(k, np.full_like(ca, np.nan))


def test_probabilities_scores_cluster_weights_and_decomposition():
    data = read("predictions.csv")
    assert all(int(r["replica"]) >= 2 and int(r["start"]) <= 299 for r in data)
    joint = np.array([[float(r[f"p{i}"]) for i in range(13)] for r in data])
    np.testing.assert_allclose(joint.sum(axis=1), 1.0, rtol=0.0, atol=1e-12)
    assert joint.min() >= 0.0
    truth = np.eye(13)[[int(r["observed_class"]) for r in data]]
    errors = ((joint - truth) ** 2).sum(axis=1)
    np.testing.assert_allclose(errors, [float(r["joint"]) for r in data])
    t, c = dec.parts(data)
    np.testing.assert_allclose(t + c, errors)
    for r in read("scores.csv"):
        if r["cohort"] != "all":
            continue
        subset = [s for s in data if all(r[k] == s[k] for k in ("domain", "mode", "method"))]
        replicas = {s["replica"] for s in subset}
        means = [
            np.mean([float(s["joint"]) for s in subset if s["replica"] == k]) for k in replicas
        ]
        assert float(r["joint"]) == pytest.approx(np.mean(means))
    assert all(r["authorized"] == "False" for r in read("gates.csv"))


def test_synthetic_multichannel_and_fallback():
    synthetic = run.synthetic()
    assert max(r["absolute_error"] for r in synthetic if r["index"] < 15) < 0.02
    m = e.load_model()
    k = e.Kernel(m)
    query = dict(state=-1, d=[0.7] * 3, unknown=True, observed=0)
    assert k.mixture(query, "context")[0] == 0
    np.testing.assert_array_equal(k.forecast(query), k.forecast(query, "constant"))


def test_candidate_pool_when_archived():
    folder = e.HERE / "pool24"
    if not folder.exists():
        pytest.skip("V24 diagnostic not archived")
    rows, summary, hashes = inspect.inspect(e.HERE.parent / "v24/results", e.load_model())
    assert hashes == json.loads((folder / "audit.json").read_text())["inputs"]
    assert all(not r["supported"] for r in rows)
    assert sum(r["attempts"] for r in summary) == 32
    assert all(r["shots"] == 2 * r["ran"] and not r["authorized"] for r in summary)
    assert len(rows) == sum(r["shots"] for r in summary)


def test_partial_mark_identification():
    raw = read("ambiguous.csv")
    for row in read("bounds.csv"):
        subset = [
            r
            for r in raw
            if (r["domain"], r["split"], r["origin"])
            == (row["domain"], row["split"], row["origin"])
        ]
        assert len(subset) == int(row["n"])
        if not subset:
            assert row["lower"] == row["upper"] == ""
            continue
        assert 0 <= float(row["lower"]) <= float(row["upper"]) <= 1
    opening = [
        json.loads(r["eligible"])
        for r in raw
        if r["domain"] == e.DOMAIN and r["origin"] == "-1" and r["split"] == "test"
    ]
    assert len(opening) == 7 and all(len(s) > 1 and 1 in s for s in opening)
