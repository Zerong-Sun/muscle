"""C1 public mathematical regressions. No GPU, network, secret or protein inputs."""
import json

import numpy as np
import pytest
from scipy.integrate import quad

import analysis as a
import kernels as k
import reference as ref
import stress as s


@pytest.mark.parametrize("m", k.SYSTEMS)
def test_exact_answers_in_physical_space(m):
    pb, tail, mean = ref.answer(m)
    def f(z):
        return ref.mix(z, m)
    assert quad(f, 0, 20)[0] == pytest.approx(pb, abs=1e-12)
    assert quad(f, m + 1, 20)[0] + quad(f, -20, -m - 1)[0] == pytest.approx(tail, abs=1e-12)
    assert quad(lambda z: k.position(z) * f(z), -20, 20)[0]/(m + 1) == pytest.approx(mean, abs=1e-12)
    z = np.linspace(-14, 14, 311)
    assert np.all(np.diff(k.position(z)) > 0)
    h = 1e-5
    np.testing.assert_allclose((k.position(z+h)-k.position(z-h))/(2*h), k.jac(z), atol=5e-10, rtol=0)


@pytest.mark.parametrize("m", k.SYSTEMS)
def test_independent_proposal_in_both_coordinates(m):
    z = np.array([-6., -.1, .1, 2.1, 4.3])
    p = ref.mix(z, m)
    q = ref.mix(z, m, .08, 1.12)
    rho, g = p / k.jac(z), q / k.jac(z)
    ratio = rho[None, :] * g[:, None] / (rho[:, None] * g[None, :])
    def metropolis(logvalue):
        return np.exp(np.minimum(0, logvalue[None, :] - logvalue[:, None]))
    exact = metropolis(k.logscore("direct", z, m))
    np.testing.assert_allclose(exact, np.minimum(1, ratio), atol=1e-14)
    first = metropolis(k.logscore("screen_only", z, m))
    second = metropolis(k.logmix(z, m) - k.rough(z, m))
    flow = p[:, None] * q[None, :]
    for mask in (exact, first * second):
        np.testing.assert_allclose(flow * mask, (flow * mask).T, atol=1e-15)
    for name in ("no_reverse", "no_jac", "screen_only"):
        flux = flow * metropolis(k.logscore(name, z, m))
        assert np.abs(flux - flux.T).sum() > .0001


def test_annealing_identity_on_finite_states():
    # Independent finite-state AIS recursion. A shift after reweighting must
    # preserve each unnormalized intermediate density, not just total mass.
    z = np.array([-5., -4., .1, 2., 4.])
    f = np.exp(k.logq(z, 4))
    forward = f.copy()
    for beta in k.BETAS:
        new = np.exp(k.tempered(z, 4, beta))
        forward = forward * (new / f)
        if beta < 1:
            trans = np.minimum(1, new[None, :]/new[:, None]) / len(z)
            trans[np.diag_indices(len(z))] += 1 - trans.sum(1)
            forward = forward @ trans
        np.testing.assert_allclose(forward, new, atol=1e-15)
        f = new
    np.testing.assert_allclose(forward, ref.mix(z, 4))


@pytest.mark.parametrize("name", k.METHODS)
def test_repeatability_and_provenance(name):
    z, w, stats, stages = k.sample(name, 4, 1024, 7)
    a1, b1, _, _ = k.sample(name, 4, 1024, 7)
    np.testing.assert_array_equal(a1, z)
    np.testing.assert_array_equal(b1, w)
    assert len(w) == len(z) == 1024
    assert w.sum() == pytest.approx(1., abs=1e-13)
    assert stats["ab"] <= stats["attempt_ab"]
    assert stats["ba"] <= stats["attempt_ba"]
    if name in k.CHAINS:
        assert stats["proposed"] == 1024
        assert stats["discarded"] == 32 * 65
    if name == "delayed":
        assert stats["target_calls"] < stats["raw_draws"]
        assert stats["accepted"] < stats["stage1"]
    if name == "bridge":
        assert len(stages) == 5
        assert stats["target_calls"] == 5 * 1024
        assert sum(r["accepted"] for r in stages) == stats["accepted"]
    if name == "missing":
        diag = k.diagnose(name, 4, z, w)
        assert diag["kish_frac"] == 1 and diag["occ_ess"] == 0 and diag["min_state_ess"] == 0


def test_decision_boundaries():
    rows = a.read(a.HERE/"assessment/summary.csv")
    assert len(rows) == len(k.METHODS) * len(k.SYSTEMS) * len(k.BUDGETS)
    assert not any(int(r["passed"]) for r in rows if r["method"] in k.BAD)
    assert all(int(r["passed"]) for r in rows if r["method"] == "balanced")
    for row in a.read(a.HERE/"assessment/comparisons.csv"):
        if row["decision"] != "qualified":
            assert row["speed"] == row["lower"] == ""
    assert a.integrity(a.HERE/"results")["jobs"] == 2112


@pytest.mark.parametrize("case", s.CASES)
def test_missing_region(case):
    c, sd = s.CASES[case]
    def fn(z):
        return .64 * s.density(z, -4, 1.) + .23 * s.density(z, 4, .9) + .13 * s.density(z, c, sd)
    truth = s.solution(case)
    np.testing.assert_allclose(truth, [quad(fn, 0, 16)[0], quad(fn, c-.65, c+.65)[0]])
    for name in s.ARMS:
        y = s.propose(name, 512, 3)
        assert len(y) == 512
        if "mirror" in name:
            np.testing.assert_allclose(np.sort(y), np.sort(-y))
        # Off-center/asymmetric target weights must never be mirrored blindly.
        w, diagnostics = s.evaluate(case, name, y)
        assert diagnostics["pb"] != pytest.approx(.5)
        assert np.all(w > 0)
        assert 0 <= s.no_hit(case, name, 512) <= 1
    assert s.no_hit(case, "wide_mirror", 512) == 0


def test_manifest_is_fail_closed(tmp_path):
    # Synthetic checksums only; the original run is never modified.
    (tmp_path/"q").write_text("changed")
    (tmp_path/"manifest.json").write_text(json.dumps({"outputs":{"q":"wrong"}}))
    with pytest.raises(ValueError, match="modified data"):
        a.integrity(tmp_path)
