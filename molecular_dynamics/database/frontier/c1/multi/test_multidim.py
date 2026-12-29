"""Independent C1-multi checks for density ratios, moments, and rejection."""
import csv
import math

import study as s
import numpy as np
import pytest
from scipy.integrate import quad


def test_marginals():
    def p(z):
        return s.density(z, s.TARGET)
    def q(z):
        return s.density(z, s.PROPOSAL)
    assert quad(p, -24, 24)[0] == pytest.approx(1., abs=1e-12)
    assert quad(q, -40, 40)[0] == pytest.approx(1., abs=1e-12)
    pb, pc = s.truth()[:2]
    assert quad(p, 0, 24)[0] == pytest.approx(pb, abs=1e-12)
    assert quad(p, -.15, 1.15)[0] == pytest.approx(pc, abs=1e-12)


@pytest.mark.parametrize("d", s.DIMS)
def test_gaussian_log_ratio_and_signed_noise(d):
    z, noise = s.draw(d, 512, 17)
    assert np.unique(z).size == len(z)
    np.testing.assert_array_equal(np.sort(z), np.sort(-z))
    mu = s.center(z, d)
    sign = np.array([(-1)**j for j in range(d)])
    r0 = noise @ sign / np.sqrt(d)
    for a, method in [(.1,"offset_010"), (.35,"offset_035")]:
        y = mu + noise + a*sign
        r = (y - mu) @ sign / np.sqrt(d)
        np.testing.assert_allclose(r - r0, a*np.sqrt(d), atol=1e-13, rtol=0)
        # Direct formula from the projection of the input noise.
        np.testing.assert_allclose(s.log_fast_ratio(method, y, mu),
                                   -a*np.sqrt(d)*r0 - d*a*a/2, atol=1e-13, rtol=0)


@pytest.mark.parametrize("mu,sigma", [(.7,1.6), (-.35,1.6), (.5,1.)])
def test_second_moment_by_numerical_integration(mu, sigma):
    # Reference independent of the multivariate implementation.
    def square(y):
        return sigma / math.sqrt(2*math.pi) * math.exp(-(y-mu)**2 + .5*(y/sigma)**2)
    expected = sigma**2 / np.sqrt(2*sigma**2-1) * np.exp(mu*mu/(2*sigma**2-1))
    assert quad(square, -14, 14)[0] == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("d", s.DIMS)
def test_false_pass_if_only_slow_coordinate_scored(d):
    exact, _ = s.simulate("restore", d, 2048, 1)
    corrected, _ = s.simulate("offset_035", d, 2048, 1)
    wrong, _ = s.simulate("skip_ratio", d, 2048, 1)
    for field in ["pb", "window", "ess_fraction", "max_weight"]:
        assert exact[field] == wrong[field]
    assert wrong["y_sha"] == corrected["y_sha"]
    assert wrong["r"] - exact["r"] == pytest.approx(.35*np.sqrt(d), abs=2e-13)


def test_gate_enforcement_and_regressions():
    with (s.HERE/"results/summary.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 45
    assert not any(int(r["passed"]) for r in rows if r["method"] == "skip_ratio")
    assert all(int(r["passed"]) for r in rows if r["method"] == "restore")
    assert not any(int(r["passed"]) for r in rows if float(r["theory"]) < .08)
    assert not any(int(r["passed"]) for r in rows if int(r["ok_n"]) < 30)
