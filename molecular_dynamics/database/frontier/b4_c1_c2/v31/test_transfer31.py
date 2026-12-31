"""Offline V31 verification. All held-out checks run only on the sealed MD outputs."""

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
    saved_path = sys.path
    names = ("analyze31", "run31", "score31")
    saved = {k: sys.modules.pop(k) for k in names if k in sys.modules}
    sys.path = [str(HERE), *sys.path]
    try:
        yield importlib.import_module("analyze31")
    finally:
        sys.path = saved_path
        for k in names:
            sys.modules.pop(k, None)
        sys.modules.update(saved)


def test_plans_no_reference_or_result_access(audit, monkeypatch):
    r = audit.r
    load = np.load
    allowed = {p for d in r.DOMAINS for p in (r.source(d), r.V29 / d / "pool.npz")}

    def guard(p, *args, **kwargs):
        assert Path(p) in allowed
        return load(p, *args, **kwargs)

    monkeypatch.setattr(np, "load", guard)
    for d in r.DOMAINS:
        assert r.plan(d) == r.read(OUT / d / "plan.json")
    assert (
        len(
            {
                r.seed(d, i, j, k)
                for d in r.DOMAINS
                for i in range(8)
                for j in (1, 2)
                for k in (0, 1)
            }
        )
        == 96
    )


def test_exact_factor_balance_and_independent_variance(audit):
    designs = audit.r.designs()
    assert [len(m) for m in designs.values()] == [8, 36, 70]
    for name, m in designs.items():
        assert np.unique(m, axis=0).shape == m.shape
        assert (m.sum(1) == 4).all() and (m.mean(0) == 0.5).all()
        if name != "uniform":
            assert (m[:, :4].sum(1) == 2).all()
        if name == "quota":
            for f in (np.arange(8) % 2, np.arange(8) // 2 % 2):
                assert (m @ f == 2).all()
        outcome = np.arange(8) % 2
        metric = audit.enumerate_design(m, outcome, 0)
        assert metric["expected_count"] == 2
        assert (metric["variance"] == 0) == (name == "quota")
        combined = audit.combine([metric] * 3)
        assert combined["estimate_variance"] == pytest.approx(metric["variance"] / 3)
        assert combined["probability_all_domains_both"] == pytest.approx(
            metric["both_probability"] ** 3
        )


def test_disulfide_geometry_and_intermediate_A(audit):
    for d, n, nss in zip(audit.r.DOMAINS, (904, 955, 911), (2, 5, 0), strict=True):
        s = audit.s
        g = s.Geometry(d)
        pairs = np.asarray(audit.r.read(OUT / d / "plan.json")["pairs"]) - 1
        assert g.gate(g.ref) and s.states(g.ref[g.ca], pairs) == 0
        assert (g.sulfur == 2).sum() == nss
        contacts = s.contact_pairs(len(g.ca), pairs)
        assert len(contacts) == n and not set(pairs.ravel()).intersection(contacts.ravel())
        if nss:
            i, j = g.edges[g.sulfur == 2][0]
            broken = g.ref.copy()
            broken[j] = broken[i]
            assert not g.gate(broken)
            assert g.hi[g.sulfur == 2].min() == 0.24
        mirrored = g.ref.copy()
        ca, _, _, ha = g.hands[1]
        mirrored[ha] = 2 * mirrored[ca] - mirrored[ha]
        assert not g.gate(mirrored)


def test_opposite_thresholds_and_unsupported_axis(audit):
    s = audit.s
    pairs = np.array([[0, 3], [1, 3], [2, 3]])
    x = np.zeros((4, 6, 3))
    x[:, 3, 0] = [0.76, 0.77, 0.829, 0.83]
    x[:, 5, 0] = [0.62, 0.64, 0.91, 0.96]
    np.testing.assert_array_equal(s.states(x, pairs), [-1, 0, 0, 1])
    other = np.array([[4, 5]])
    counts, coef = s.axis(x, pairs, other)
    assert counts == [1, 1]
    assert s.project(x[:1], other, coef, -1) == 1
    assert s.project(x[-1:], other, coef, 1) == 1
    assert s.project(x, other, coef, 1) == 0
    assert s.axis(x[:3], pairs, other)[1] is None
    flat = x.copy()
    flat[:, 5, 0] = 0.47
    assert s.axis(flat, pairs, other)[1] is None
    assert s.project(x, other, None, -1) is None


def test_full_ledger_and_seed_pairing(audit):
    with (OUT / "candidates.csv").open() as f:
        records = {(r["domain"], r["arm"], int(r["id"])): r for r in csv.DictReader(f)}
    assert len(records) == 48
    for d in audit.r.DOMAINS:
        plan, _, logs = audit.verify_logs(OUT / d)
        keys = {
            (row["id"], row["phase"]): (row["velocity"], row["noise"])
            for row in logs["direct"]["shots"]
        }
        for shot in logs["deep"]["shots"]:
            assert keys[shot["id"], shot["phase"]] == (shot["velocity"], shot["noise"])
        i, j = (np.asarray(plan["pairs"]) - 1).T
        for arm in ("deep", "direct"):
            with np.load(OUT / d / (arm + ".npz")) as z:
                for k, idx in enumerate(z["ids"]):
                    row = records[d, arm, idx]
                    x = z["paths"][k * 2 : k * 2 + 2, -3:]
                    lengths = np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)
                    target = (lengths >= 0.83).all() if idx < 4 else (lengths < 0.77).all()
                    assert bool(int(row["local"])) == bool(int(row["physical"]) and target)
                    axes = [row[f"score_{i}"] for i in (2, 3, 4)]
                    assert bool(int(row["strict"])) == bool(
                        int(row["local"]) and all(x and float(x) >= 0.5 for x in axes)
                    )


def test_full_replay_and_shared_overhead(audit):
    audit.main(OUT, True)
    costs = audit.r.read(OUT / "costs.json")
    for c in costs["stages"].values():
        billed = c["deep"]["charged_full_s"] + c["direct"]["charged_full_s"]
        assert billed == pytest.approx(c["all_s"] + c["shared_s"] + c["md_control_s"])
        for arm in ("deep", "direct"):
            assert c[arm]["quota_replay_s"] < c[arm]["charged_full_s"]
    assert not audit.r.read(OUT / "comparison.json")["speed_identified"]
