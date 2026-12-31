"""Replay frozen V36 decisions and check that the waveform override is removed."""

import importlib
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def modules():
    old = sys.path
    sys.path = [str(HERE), str(HERE.parent / "v30"), *old]
    try:
        yield importlib.import_module("audit30"), importlib.import_module("run36")
    finally:
        sys.path = old


def test_protocol_single_points_and_trials(modules):
    audit, _ = modules
    audit.main(36, True)
    allrows, _ = audit.audit(36)
    control, guided = allrows[-2:]
    assert (control["accepted"], guided["accepted"]) == (24, 13)
    assert guided["mean_retained_nm"] < control["mean_retained_nm"]
    assert all(r["accepted_cross"] == r["opposite_at_observation"] == 0 for r in allrows)


def test_each_scale_excludes_its_own_domain(modules):
    audit, version = modules
    for d in audit.f.DOMAINS:
        visited = []
        original = np.genfromtxt

        def guard(file, *a, visited=visited, d=d, original=original, **kw):
            visited.append(file.parent.name)
            assert file.parent.name != d
            return original(file, *a, **kw)

        with patch.object(np, "genfromtxt", guard):
            coeff = version.scale(d)
        assert set(visited) == set(audit.f.DOMAINS) - {d}
        assert 0 < coeff < 1 and coeff == audit.coefficient(36, d)


def test_frozen_driver_scale_and_seed_even_on_failure(modules):
    audit, version = modules
    f = version.run.f
    wave = f.waveform
    for n, d in enumerate(f.DOMAINS):

        def inspect(domain, folder, d=d, n=n):
            assert f.SEED == 2026123136
            values = f.waveform()
            np.testing.assert_allclose(values, wave() * version.scale(d), atol=1.0e-12, rtol=0)
            np.testing.assert_allclose(values, -values[::-1], atol=1.0e-12, rtol=0)
            trials = audit.rows(HERE / "results" / d / "shots.csv")
            with np.load(HERE / "results" / d / "states.npz") as z:
                for row, obs in zip(trials, z["profiles"], strict=True):
                    seed, direction, u = f.choose(domain, row["id"], obs[0])
                    assert (row["seed"], row["sign"], row["u"]) == (seed, direction * row["arm"], u)
                    rng = np.random.default_rng([2026123136, n, int(row["id"])])
                    assert seed == int(rng.integers(1, 2147483647))
            raise RuntimeError("no propagation in test")

        with (
            patch.object(version.run, "launch", inspect),
            pytest.raises(RuntimeError, match="no propagation"),
        ):
            version.launch(d, None)
        assert f.SEED == 2026123120 and f.waveform is wave
