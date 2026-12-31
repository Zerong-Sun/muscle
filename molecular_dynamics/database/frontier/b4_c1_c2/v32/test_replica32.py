"""CPU-only checks for replica separation, geometry and probability arithmetic."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest


def isolated():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        for name in ("forecast32", "geometry32", "null32"):
            sys.modules.pop(name, None)
        import forecast32
        import geometry32
        import null32

        return forecast32, geometry32, null32


a, g, b = isolated()


def read(file):
    with (a.HERE / file).open() as h:
        return list(csv.DictReader(h))


def test_extremal_unknown_replica_and_decision():
    counts = np.array([[4, 0, 0], [10, 0, 0], [0, 0, 0]])
    x = a.bounds(counts)
    assert x["n"] == 2 and x["majority"] == 0
    vertices = (2 * x["equal"] + np.eye(3)) / 3
    np.testing.assert_allclose(vertices.min(axis=0), x["lower"])
    np.testing.assert_allclose(vertices.max(axis=0), x["upper"])
    np.testing.assert_allclose(vertices.mean(0), x["shrink"])
    # Symmetric simplex has the same radius in all directions.
    np.testing.assert_allclose(np.sum((vertices - x["shrink"]) ** 2, axis=1), 2.0 / 27)
    assert a.bounds(np.array([[2, 1], [2, 1]]))["majority"] == -1
    assert a.bounds(np.array([[2, 0], [0, 0]]))["majority"] == -1
    empty = a.bounds(np.zeros((2, 3), int))
    assert not empty["n"] and empty["majority"] == -1
    np.testing.assert_array_equal(empty["equal"], np.full(3, 1.0 / 3))


def test_prefix_uses_no_futures():
    refs = a.e.load_refs(a.e.DOMAIN)
    d = a.e.distances(refs[3], a.e.load_model()["pairs"])
    base = a.records(d, 3)
    d[200:] = 0.7
    revised = a.records(d, 3)
    for key in base["prefix"]:
        np.testing.assert_array_equal(base["prefix"][key], revised["prefix"][key])
    assert not np.array_equal(base["suffix"]["occupancy"], revised["suffix"]["occupancy"])
    train = np.array([[1, 3], [3, 1]])
    p, _ = a.predictions(train, np.array([4, 0]))
    np.testing.assert_allclose(p["adapt"], [2.0 / 3, 1.0 / 3])
    p, _ = a.predictions(train, np.array([0, 0]))
    np.testing.assert_array_equal(p["prefix"], p["equal"])


def test_every_prediction_is_out_of_replica_and_scored_correctly():
    a.verify()
    for row in read("results/predictions.csv"):
        assert row["replica"] not in row["train"].split("|")
        if row["split"] != "loo":
            assert row["train"] == "0|1" and int(row["replica"]) >= 2
        p = np.array(json.loads(row["forecast"]))
        assert min(p) >= 0 and p.sum() == pytest.approx(1.0)
        n = int(row["n"])
        counts = np.array(json.loads(row["target_counts"]))
        assert counts.sum() == n
        if n:
            y = np.repeat(np.eye(len(counts)), counts, axis=0)
            assert float(row["brier"]) == pytest.approx(np.mean(np.sum((y - p) ** 2, axis=1)))
            assert float(row["error"]) == pytest.approx(np.sum((y.mean(axis=0) - p) ** 2))
            if row["task"] != "occupancy":
                assert float(row["first_brier"]) == pytest.approx(np.mean((y[:, 12] - p[12]) ** 2))
        else:
            assert row["error"] == row["brier"] == ""


def test_reference_clocks_and_prior_sanity_check():
    rows = read("results/null_scores.csv")
    all_scores = {r["method"]: float(r["joint_brier"]) for r in rows if r["domain"] == "all"}
    assert all_scores["half"] < all_scores["hierarchy"] < all_scores["equal"]
    assert all_scores["flat"] == pytest.approx(12.0 / 13)
    assert (
        sum(int(r["n"]) for r in read("results/null_replicas.csv") if r["method"] == "equal") == 420
    )
    assert all(r["emit"] == "False" for r in read("results/channels.csv"))
    expected = json.loads((a.HERE / "results/null_source.json").read_text())["sha256"]
    assert (
        expected
        == hashlib.sha256((a.HERE.parent / "v25/results/predictions.csv").read_bytes()).hexdigest()
    )


def test_continuous_score_matches_direct_pairwise_computation():
    ref = g.Reference("1gcyA02")
    y = ref.groups[2, 1][10:15]
    other = ref.groups[4, 1]
    direct = np.sqrt(((y[:, None] - other[None, :]) ** 2).mean(axis=2))
    inner = np.sqrt(((other[:, None] - other[None, :]) ** 2).mean(axis=2))
    score = ref.scores(y)[4][1]
    np.testing.assert_allclose(score, direct.mean(axis=1) - inner.mean() / 2, rtol=0, atol=1.0e-12)
    assert ref.assess(ref.reference_scores, 1, 4, heldout=4) is None
    assert not set(ref.pairs.ravel()) & set((np.array(ref.markers) - 1).ravel())
    expected = np.quantile(
        ref.reference_scores[4][1][ref.offset[3, 1]], 0.95, method="inverted_cdf"
    )
    assert ref.assess(ref.reference_scores, 1, 4, heldout=2)["cutoff"] == pytest.approx(expected)


def test_eligibility_and_referenced_pair_distances_are_rotation_invariant():
    assert g.quantile([np.zeros(100), np.ones(1)]) == 1.0
    ref = g.Reference("1kloA01")
    assert ref.roles == [3]
    assert ref.assess(ref.reference_scores, 1, 2) is None
    coordinates = a.e.load_refs("1kloA01")[4, 0].astype(float)
    m = np.array([[0, 0, 1.0], [1.0, 0, 0], [0, 1.0, 0]])
    np.testing.assert_allclose(
        g.continuous(coordinates, ref.pairs),
        g.continuous(coordinates @ m + [1.5, -0.4, 0.2], ref.pairs),
        atol=1.0e-13,
        rtol=0.0,
    )


def test_v28_binary_reproduction_and_diagnosis():
    old = read("../v28/results/sensitivity.csv")
    for r in read("diagnostic/weakest.csv"):
        values = [
            float(u["single_min"])
            for u in old
            if u["id"] == r["id"] and u["arm"] == r["arm"] and u["reference"] == r["reference"]
        ]
        assert len(values) == 2 and min(values) == pytest.approx(float(r["single_min"]), abs=1e-12)
        assert float(r["positive"]) + float(r["negative"]) == pytest.approx(float(r["difference"]))
    reference = [
        r
        for r in read("diagnostic/ref_validation.csv")
        if r["domain"] == "1gcyA02" and r["reference"] == "4" and r["target"] == "1"
    ]
    assert sum(int(r["n"]) for r in reference) == 182
    assert all(float(r["p_binary"]) == 0 for r in reference)
    observed = g.Reference("1gcyA02").candidates(g.v28())
    joints = [r for r in observed["candidates"] if r["arm"] == "joint"]
    assert [r["id"] for r in joints if r["local"]] == [3, 7]
    assert [r["id"] for r in joints if r["support_all"]] == [11]


def test_v31_actual_ids_and_external_scores():
    pool = a.HERE.parent / "v31/results"
    if not (a.HERE / "pool31/timing.json").exists():
        pytest.skip("V31 MD not complete")
    stored = json.loads((a.HERE / "pool31/timing.json").read_text())["v31_hashes"]
    for domain in g.POOL:
        items, checksums = g.v31(pool, domain)
        assert all(stored[p] == v for p, v in checksums.items())
        expected = [r for r in read("pool31/candidates.csv") if r["domain"] == domain]
        results = g.Reference(domain).candidates(items)["candidates"]
        for old, new in zip(expected, results, strict=True):
            assert {k: str(v) for k, v in new.items()} == old
        for arm, idx, target, x in items:
            assert arm in ("direct", "deep") and x.shape[:2] == (2, 3)
            assert target == (1 if idx < 4 else -1)


def test_v31_supplement_does_not_replace_original_gate():
    def key(r):
        return r["domain"], r["arm"], r["id"]

    original = {key(r): r for r in read("../v31/results/candidates.csv") if int(r["ran"])}
    supplement = read("pool31/candidates.csv")
    assert {key(r) for r in supplement} == set(original)
    for r in supplement:
        old = original[key(r)]
        assert (r["local"] == "True") == bool(int(old["sustained"]))
        assert (r["binary_all"] == "True") == all(
            float(old[f"score_{i}"]) >= 0.5 for i in (2, 3, 4)
        )
        assert bool(int(old["strict"])) == (bool(int(old["local"])) and r["binary_all"] == "True")
    for r in read("pool31/details.csv"):
        score = float(original[key(r)]["score_" + r["reference"]])
        assert score == pytest.approx(float(r["binary_min"]) + 0.5, abs=1e-11)
    assert [key(r) for r in supplement if r["local_and_support"] == "True"] == [
        ("1kwgA03", "deep", "5")
    ]
    assert original["1kwgA03", "deep", "5"]["strict"] == "0"
