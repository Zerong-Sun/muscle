"""Independent analytical, stochastic, provenance and failure-mode tests."""

import json
import tempfile

import analyze as a
import engine as e
import numpy as np
import pytest
import verify as v
from budget import campaign


@pytest.mark.parametrize("h", [0, 6])
def test_independent_birth_death_mfpt(h):
    q, b, alpha, dt, _ = e.model(h)
    k, m, eta, rate = e.solve(q, b, alpha)
    np.testing.assert_allclose(q.sum(1) + b, 1, rtol=0, atol=1e-14)
    np.testing.assert_allclose(k.sum(1), 1, rtol=0, atol=1e-14)
    # Edge-by-edge expected crossing times without a matrix solve.
    up = np.r_[np.diag(q, 1), b[-1]]
    down = np.r_[0.0, np.diag(q, -1)]
    crossing = []
    for right, left in zip(up, down, strict=True):
        crossing.append((1 + left * (crossing[-1] if crossing else 0.0)) / right)
    exact = np.cumsum(crossing[::-1])[::-1]
    np.testing.assert_allclose(exact, m, rtol=1e-9)
    assert rate * (alpha @ exact) == pytest.approx(1.0, rel=1e-9)
    np.testing.assert_allclose(eta @ k, eta, rtol=0, atol=1e-13)
    if h == 0:
        assert dt * (alpha @ exact) == pytest.approx(7.704580943617, rel=1e-10)


def test_martingale_variance():
    q, b, a, _, _ = e.model(0)
    k, m, _, _ = e.solve(q, b, a)
    # A hit is impossible twice in four ticks. Expand the zero-hit and one-hit laws.
    nohit = np.linalg.matrix_power(q, 4)
    hit = np.linalg.matrix_power(k, 4) - nohit
    d = m[:, None] - m[None, :] - 4
    truth = (nohit * d**2 + hit * (d + a @ m) ** 2).sum(1)
    np.testing.assert_allclose(truth, e.priorities(q, b, a) ** 2, rtol=2e-8, atol=1e-7)


def test_resampling_expectation_and_splits():
    w = (np.arange(e.N, dtype=float) + 1) ** 2
    w /= w.sum()
    x = np.sin(np.arange(e.N, dtype=float) - 2.0)
    seen = []
    with e.compiled() as dll:
        for u in e.rng(0, 0, 1, 777).random((8192, e.S)):
            out = np.zeros_like(w)
            assert dll.probe(w, u, out) == 0
            assert abs(out.sum() - 1) < 1e-12
            assert out.max() > 1 / e.N and out.min() == 0
            seen.append(out @ x)
    deviations = np.array(seen) - w @ x
    assert abs(deviations.mean()) < 5 * deviations.std() / np.sqrt(len(seen))


def test_reject_reinjection_and_bad_evidence():
    model = e.model(6)
    with pytest.raises(ValueError, match="reinjection"):
        e.sample(None, model, 6, 7, 0, reinject=np.roll(model[2], 1))
    a0 = np.ones(64)
    ids = np.arange(64)
    assert a.gates(a0, a0, ids) == "pass"
    assert a.gates(a0, a0, ids * 0) == "ancestry"
    assert a.gates(a0, a0, ids, err=0.001) == "mass"
    assert a.gates(a0, a0, ids, steady=-1) == "unsteady"
    assert a.gates(a0, a0, ids, drift=0.21) == "unsteady"
    assert a.gates(a0, a0, ids, hi=1.5) == "accuracy"
    assert a.gates(a0, a0, ids, injection=False) == "wrong_source"
    assert a.gates(a0, np.r_[64, np.zeros(63)], ids) == "ancestry"
    with pytest.raises(ValueError, match="invalid family"):
        a.ess(np.array([1.0, np.nan]))


@pytest.mark.parametrize("n", [1, 2])
def test_sources_reject_tampering(n):
    a.source_check(a.BASE / f"C2-00{n}", n)
    with tempfile.TemporaryDirectory(dir=e.HERE) as tmp:
        root = e.Path(tmp)
        (root / "manifest.json").write_text(json.dumps(dict(code={}, outputs={"bad": "0" * 64})))
        (root / "bad").write_text("tampered")
        with pytest.raises(ValueError, match="changed input"):
            a.source_check(root, n)


def test_ledger_replay():
    v.verify()


def test_stratification_bounds_and_fresh_stream():
    s = campaign.ext.e
    with tempfile.TemporaryDirectory(dir=e.HERE) as tmp:
        dll = campaign.ext.compile_dll(tmp)
        row, first, roots = campaign.one(dll, s.model(6), 9, 0)
        again = campaign.one(dll, s.model(6), 9, 0)
        assert row["count_error"] < 1 + 1e-10
        np.testing.assert_array_equal(first, again[1])
        np.testing.assert_array_equal(roots, again[2])
        assert not np.array_equal(first, campaign.one(dll, s.model(6), 9, 1)[1])


def test_independent_exact_count_variance():
    from pathlib import Path

    import diagnostics

    for h in e.HEIGHTS:
        mean, var, ref, shift = diagnostics.moments(h, ticks=1)
        assert 0 < mean < 1
        assert var == pytest.approx(mean * (1 - mean), rel=1e-10)
        assert shift < 0
    v.compare(a.read(Path(diagnostics.__file__).with_suffix(".csv")), diagnostics.results())


def test_selection_is_frozen_and_confirmations_use_new_seeds():
    grid = a.read(campaign.OUT / "grid.csv")
    confirmed = a.read(campaign.OUT / "confirm.csv")
    assert len(grid) == 21 and len(confirmed) == 6
    for method in ("direct", "stratified", "pilot1"):
        eligible = [
            int(r["slots"]) for r in grid if r["method"] == method and r["decision"] == "pass"
        ]
        runs = [r for r in confirmed if r["method"] == method]
        assert {int(r["slots"]) for r in runs} == {min(eligible)}
        assert {int(r["seed"]) for r in runs} == {2026123005, 2026123006}
        for r in runs:
            assert bool(r["reported_mfpt"]) == (r["decision"] == "pass")
