"""Analytic and adversarial controls for the C5 estimators and paired ledger."""

import numpy as np
import pytest

from molecular_dynamics.database.frontier.c5.v1.physical import score
from molecular_dynamics.database.frontier.c5.v1.physical import statistics_c5 as stats
from molecular_dynamics.database.frontier.c5.v1.physical.common import aligned_rmsd, read, seed


def test_rotation_not_reflection():
    x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    moved = np.roll(x, 1, axis=-1) + [[1, 3, 7]]
    rms = aligned_rmsd(np.stack([moved, moved * [-1, 1, 1]]), x)
    assert rms[0] < 1e-12 and rms[1] > 0.1


def test_paired_u_and_exact_tail():
    d = np.array([[1, -1, 0], [1, 1, 1], [1, 0, 0]])
    np.testing.assert_allclose(stats.paired_u(d), [-1 / 3, 1.0, 0.0])
    assert stats.conditional_p(d[1:]) == pytest.approx(2 / 8)
    assert stats.conditional_p(d[:1]) == 1
    assert stats.conditional_p(np.zeros((24, 12))) == 1
    with pytest.raises(ValueError):
        stats.paired_u(d[:, :1])


def test_interval_edges_and_symmetry():
    assert stats.binom_upper(0, 24, 0.0125) == pytest.approx(1 - 0.0125 ** (1 / 24))
    assert stats.binom_upper(24, 24, 0.0125) == 1
    d = np.array([1, 1, 0, 1, -1, 0])
    lo, hi = stats.signed_limits(d)
    np.testing.assert_allclose(stats.signed_limits(-d), [-hi, -lo])
    zeros = np.zeros((24, 4), int)
    assert stats.bias("solvent", zeros, zeros)["magnitude"] == "within"
    assert stats.bias("window", 1 - zeros, zeros)["magnitude"] == "above"


def test_refuse_sparse_degenerate_or_inconsistent_repeats():
    x = np.zeros((24, 12), int)
    summary, _ = stats.environment("ion", x, x, True)
    assert summary["magnitude"] == "unknown" and summary["conservative_upper_pp"] > 10
    x[::2] = 1
    y = x.copy()
    y[:6] = 1 - y[:6]
    assert stats.environment("water", x, y, True)[0]["difference"] == "detected"
    assert stats.environment("water", x, y, False)[0]["flags"] == "repeat_mismatch"


def test_window_boundary_censoring_and_periodicity():
    r = dict(id="0", arm="dev", block=0, draw=0, u0=0, u1=0, k0=1, k1=1)
    x = np.zeros((3, 10))
    x[0, 4] = x[1, 5] = 1
    np.testing.assert_array_equal(score.peaks(x, 0.1), [1, 0, 0])
    np.testing.assert_array_equal(score.peaks(x, 0.2), [1, 1, 0])
    assert [v["first_observed_fs"] for v in score.observables([r] * 3, x, 1)] == [100, 120, ""]
    pos = np.array([[2.9, 0, 0], [0, 0, 0], [0, 0, 0], [1.0, 1.0, 1.0], [0, 0, 0], [0, 0, 0]])
    assert score.water_shell(pos, np.zeros((1, 3)), np.ones(3) * 3).tolist() == [True, False]


def test_factor_separation():
    forces = read(score.RAW / "models.json")["force_hashes"]
    score.check_forces(forces)
    forces["forcefield"]["CustomGBForce"] += "tamper"
    with pytest.raises(ValueError, match="factor"):
        score.check_forces(forces)


def test_design_pairing_seeds_and_mismatch():
    keys = {key: i for i, key in enumerate(score.expected_runs())}
    rec = [
        dict(id=i, x_hash="x", v_hash="v", seed=seed(0 if a == "dev" else 10, b, j))
        for (a, b, j), i in keys.items()
    ]
    assert len(keys) == 1592
    assert len({r["seed"] for r in rec}) == 32 + 24 * 12
    rmsd = np.zeros((len(keys), 10))
    pairs, groups = score.compare(rec, keys, rmsd, 0.1)
    assert len(pairs) == 984 and len(groups) == 7
    rec[keys["ion1", 0, 0]]["v_hash"] = "altered"
    with pytest.raises(ValueError, match="protein mismatch"):
        score.compare(rec, keys, rmsd, 0.1)
