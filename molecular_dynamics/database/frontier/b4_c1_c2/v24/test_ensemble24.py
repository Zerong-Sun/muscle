"""CPU-only V24 tests. No propagation, no generated cache in the archive."""

import csv
import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"


@pytest.fixture(scope="module")
def audit():
    names = (
        "analyze24",
        "run24",
        "study18",
        "score16",
        "trial16",
        "collective",
        "report",
        "kernel15",
        "backbone18",
    )
    saved = {k: sys.modules.pop(k) for k in names if k in sys.modules}
    previous = sys.path
    sys.path = [str(HERE), *previous]
    try:
        yield importlib.import_module("analyze24")
    finally:
        sys.path = previous
        for key in names:
            sys.modules.pop(key, None)
        sys.modules.update(saved)


def test_plan_uses_only_pool_before_selection(audit, monkeypatch):
    r = audit.r
    original = np.load

    def guard(f, *a, **kw):
        assert Path(f) == r.POOL / "pool.npz"
        return original(f, *a, **kw)

    monkeypatch.setattr(np, "load", guard)
    p = r.plan()
    assert p == r.read(OUT / "plan.json")
    assert p["draws"] == r.read(HERE / "preflight/plan.json")["draws"]
    assert p["draws"]["balanced"]["selected"] == [2, 3, 4, 5, 8, 10, 13, 15]
    assert len({r.seed(i, j, k) for i, j, k in np.ndindex(16, 3, 2)}) == 96


def test_all_designs_are_unique_with_equal_marginals(audit):
    designs = audit.r.designs()
    assert [len(x) for x in designs.values()] == [90, 1296, 12870]
    for mode, m in designs.items():
        assert np.unique(m, axis=0).shape == m.shape
        assert (m.sum(1) == 8).all() and (m.mean(0) == 0.5).all()
        g = m.reshape(-1, 4, 4)
        if mode != "uniform":
            assert (g.sum(2) == 2).all()
        if mode == "balanced":
            assert (g.sum(1) == 2).all()


def test_exact_quota_effect_depends_on_outcomes(audit):
    designs = audit.r.designs()
    stage = np.tile([0, 1, 0, 0], 4)
    rates = {k: audit.exact(m, stage, 0) for k, m in designs.items()}
    assert all(r["expected_count"] == 2 for r in rates.values())
    assert rates["balanced"]["variance"] == 0
    assert rates["source"]["zero_probability"] == pytest.approx(1 / 16)
    diagonal = np.eye(4).ravel()
    variances = {k: audit.exact(m, diagonal, 0)["variance"] for k, m in designs.items()}
    assert variances["balanced"] > variances["uniform"]
    with pytest.raises(AssertionError):
        audit.exact(designs["balanced"][:-1], stage, 0)


def test_budget_charges_setup_and_excludes_partial_pairs(audit):
    batches = [
        (6.0, [dict(id=0, propagation_s=2.0), dict(id=1, propagation_s=1.0)]),
        (5.0, [dict(id=2, propagation_s=4.0)]),
    ]
    assert audit.budget_prefix(4.99, batches) == ([], 0.0)
    assert audit.budget_prefix(5.0, batches) == ([0], 5.0)
    assert audit.budget_prefix(10.9, batches) == ([0, 1], 6.0)
    assert audit.budget_prefix(11.0, batches) == ([0, 1, 2], 11.0)


def test_mh_logs_and_forgery(audit):
    for part in ("chosen", "extra"):
        p = OUT / (part + "-deep")
        with np.load(p / "correction.npz") as z:
            ledger = audit.r.read(p / "deep.json")["ledger"]
            for trace, entry in zip(z["logs"], ledger, strict=True):
                audit.check_trace(trace, entry)
                forged = trace.copy()
                forged[0, 5] = 0.0
                with pytest.raises(AssertionError):
                    audit.check_trace(forged, entry)


def test_reference_free_reclassification_and_paired_seeds(audit):
    with (OUT / "segments.csv").open() as f:
        logs = {(r["arm"], int(r["id"]), int(r["phase"])): r for r in csv.DictReader(f)}
    with (OUT / "candidates.csv").open() as f:
        records = {(r["arm"], int(r["id"])): r for r in csv.DictReader(f)}
    for arm in ("direct", "deep"):
        with np.load(OUT / (arm + ".npz")) as z:
            assert z["paths"].shape == (len(z["ids"]) * 2, 11, 56, 3)
            for i, x in zip(z["ids"], z["paths"].reshape(-1, 2, 11, 56, 3), strict=True):
                record = records[arm, i]
                dist = np.linalg.norm(x[:, :, [24, 25, 27]] - x[:, :, 50:51], axis=-1)
                opened = (dist >= 0.83).all(-1)
                local = bool(
                    int(record["heavy_ok"]) and int(record["backbone_ok"]) and opened[:, -3:].all()
                )
                assert local == bool(int(record["local"]))
                for n in ("1185", "1155"):
                    assert bool(int(record["pass_" + n])) == (
                        local and float(record["min_" + n]) >= 0.5
                    )
                for j in (1, 2):
                    row = logs[arm, i, j]
                    for key in ("velocity", "noise"):
                        assert row[key] == logs["direct", i, j][key]
                    np.testing.assert_array_equal(
                        [s == "O" for s in row["state_trace"]], opened[j - 1]
                    )


def test_all_receipts_and_costs(audit):
    audit.main(OUT, True)
    c = audit.r.read(OUT / "costs.json")
    assert c["v22_s"] == audit.r.read(audit.r.POOL / "pool.json")["total_s"]
    assert c["joint_s"] == pytest.approx(
        c["v22_s"] + c["freeze_s"] + c["stages"]["chosen-deep"]["total_s"]
    )
    assert c["prefix_direct"]["spent_s"] <= c["joint_s"]
    assert c["all_s"] >= c["joint_s"] + c["direct_s"]
    comp = audit.r.read(OUT / "comparison.json")
    for d in comp["designs"].values():
        for metric in d["metrics"].values():
            assert metric["expected_count"] / 8 == pytest.approx(metric["pool_rate"])
    assert not comp["speed_identified"]


def test_independent_projection_without_guided_contacts(audit):
    # Reconstruct the 1,155-contact axis without using the V11 score functions.
    with np.load(HERE.parents[1] / "internal/data/1gcyA02.npz") as data:
        refs = data["refs"][2:]
    edges = audit.r.read(HERE.parent / "v11/results/1gcyA02/edges.json")
    guided = {(e["i"], e["j"]) for e in edges}
    excluded = {24, 25, 27, 50}
    pairs = [
        (i, j)
        for i in range(56)
        for j in range(i + 4, 56)
        if i not in excluded and j not in excluded and (i, j) not in guided
    ]
    assert len(pairs) == 1155
    i, j = np.asarray(pairs).T

    def contacts(x):
        return np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1) < 0.80

    d = np.linalg.norm(refs[:, :, [24, 25, 27], :] - refs[:, :, 50:51, :], axis=-1)
    anchors = []
    for mask in ((d < 0.77).all(-1), (d >= 0.83).all(-1)):
        anchors.append(
            np.mean([contacts(x[take]).mean(0) for x, take in zip(refs, mask, strict=True)], axis=0)
        )
    delta = anchors[1] - anchors[0]
    with (OUT / "candidates.csv").open() as f:
        table = {(r["arm"], int(r["id"])): r for r in csv.DictReader(f)}
    for arm in ("deep", "direct"):
        with np.load(OUT / (arm + ".npz")) as z:
            values = (contacts(z["paths"][:, -3:]) - anchors[0]) @ delta / (delta @ delta)
            for idx, s in zip(z["ids"], values.reshape(-1, 2, 3), strict=True):
                assert s.min() == pytest.approx(float(table[arm, idx]["min_1155"]), abs=1e-10)
