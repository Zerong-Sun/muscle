"""Forward limits, model isolation and an independent feasibility check of LP witnesses."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("scipy")

from molecular_dynamics.database.frontier.a3.v1 import forward as f
from molecular_dynamics.database.frontier.a3.v1 import predict, score

RUN = predict.HERE / "results/2026-12-29/run-01"


def test_debye_dimer_is_invariant_and_has_the_correct_slope():
    x = np.array([[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]])
    q = np.array([0.0, 0.001, np.pi / 2])
    i = f.debye(x, q)
    assert np.allclose(i, f.debye(x[:, :, ::-1] + 13, q))
    assert i[0, 0] == 1 and i[0, 2] == pytest.approx(0.5)
    assert -3 * np.log(i[0, 1]) / q[1] ** 2 == pytest.approx(1.0, abs=1e-6)
    assert f.geometry(x)[0][0] == 1


def test_average_is_after_the_response():
    w = np.array([0.75, 0.25])
    d = np.array([1.0, 17.0])
    assert w @ f.fret(d) > 0.74
    assert f.fret(w @ d) == 0.5
    hist = f.histogram(d, w)
    assert (hist[1], hist[-1]) == (0.75, 0.25)


@pytest.mark.parametrize("r", [-1.0, np.inf, np.nan])
def test_forbid_nonphysical_inputs(r):
    with pytest.raises(ValueError):
        f.fret(r)
    with pytest.raises(ValueError):
        f.probability([r, 1 - r], 2)


def test_equal_and_ragged_distributions():
    assert np.allclose(f.minimum_kl([4.0, 4.0], 2.0), [0.5, 0.5])
    assert np.allclose(f.minimum_kl([1.0, 1.0, 7.0], 2.0), [0.25, 0.25, 0.5])
    with pytest.raises(ValueError):
        f.minimum_kl([1.0, 2.0], 2.0)
    with pytest.raises(ValueError):
        f.bounds([4.0], [1.0, 2.0], 2.0)


def test_lp_recovers_known_extrema_or_declares_infeasible():
    x, r = np.array([4.0, 4.0]), np.array([1.0, 8.0])
    assert [a for a, _ in f.bounds(x, r, 2.0)] == [0.0, 1.0]
    truth = np.array([0.07, 0.93]) @ f.fret(r)
    result = f.bounds(x, r, 2.0, truth, (0, 0))
    np.testing.assert_allclose([a for a, _ in result], [0.07, 0.07])
    assert f.bounds(x, r, 4.0, truth) is None
    assert f.bounds(x, r, 2.0, 0, (0, 0)) is None


def test_freeze_is_checked_before_any_labels(tmp_path, monkeypatch):
    for name in (*predict.FROZEN, "freeze.json"):
        (tmp_path / name).write_bytes((RUN / name).read_bytes())
    expected = predict.digest(tmp_path / "freeze.json")
    score.check_receipt(tmp_path, expected)
    monkeypatch.setattr(score, "HELD", tmp_path / "nonexistent.csv")
    (tmp_path / "predictions.csv").write_bytes(b"changed\n")
    with pytest.raises(ValueError, match="Freeze"):
        score.score(tmp_path, expected)


def test_predictor_does_not_open_holdout(tmp_path, monkeypatch):
    original = Path.open

    def gate(self, *args, **kwargs):
        if self == score.HELD:
            pytest.fail("Holdout leakage")
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Path, "open", gate)
    d = tmp_path / "trial"
    receipt = predict.predict(d)
    score.check_receipt(d, receipt)
    assert json.loads((d / "choice.json").read_text())["priority"] == "N01"
    with pytest.raises(FileExistsError):
        predict.predict(d)


def test_do_not_join_different_buffers(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text(score.HELD.read_text().replace("N01,N,", "N01,D,"))
    with pytest.raises(ValueError, match="condition"):
        predict.by_id(path, "efficiency", "y_pt")


def test_archive_extreme_points_match_both_channels():
    fits = predict.by_id(predict.FIT, "rg_nm", "x_pt")
    held = predict.by_id(score.HELD, "efficiency", "y_pt")
    base = np.concatenate([f.chain(s) for s in f.SEEDS])
    witness = defaultdict(list)

    def key(row):
        return tuple(row[k] for k in ("id", "support", "channels", "r0_nm", "band_scale"))

    for row in predict.read(RUN / "witnesses.csv"):
        witness[key(row), row["side"]].append((int(row["index"]), float(row["mass"])))
    supports = {}
    intervals = predict.read(RUN / "bounds.csv")
    assert len(intervals) == 210
    checks = 0
    for row in intervals:
        if row["feasible"] == "False":
            assert not row["lower"] and not row["upper"]
            continue
        name = row["id"]
        sample = (name, row["support"])
        if sample not in supports:
            x = base
            if sample[1] == "expanded":
                x = np.concatenate([base, *[f.chain(s, fits[name]) for s in f.SEEDS]])
            supports[sample] = f.geometry(x)
        rg, d = supports[sample]
        width = float(row["band_scale"])
        for side in ("lower", "upper"):
            idx, mass = zip(*witness[key(row), side], strict=True)
            i = np.array(idx)
            w = np.array(mass)
            assert abs(w.sum() - 1) < 1e-8 and w.min() >= 0
            assert abs(np.sqrt(w @ rg[i]) - fits[name]) <= 0.05 * width + 1e-7
            assert abs(w @ (d[i] <= 2) - float(row[side])) < 1e-7
            if row["channels"] == "joint":
                eff = 1 / (1 + (d[i] / float(row["r0_nm"])) ** 6)
                assert abs(w @ eff - held[name]) <= 0.02 * width + 1e-7
            checks += 1
    assert checks >= 400


def test_archived_summaries_are_not_population_labels():
    audit = json.loads((RUN / "audit.json").read_text())
    assert not audit["physical_population_allowed"] and not audit["rates_allowed"]
    assert audit["intervals"]["expanded_joint"]["spans_majority"] == 8
    assert audit["failures"] == {"prior": 0, "guided": 3, "reweighted": 4}
    assert all(
        r["valid_population"] == r["valid_time"] == "False"
        for r in predict.read(RUN / "observables.csv")
    )
