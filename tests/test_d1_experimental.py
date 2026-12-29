"""Checks of experimental provenance, blocked holdouts, loss masking and abstention."""

import json

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v2.experimental import model, replay


def test_published_three_points_and_probe_mismatch():
    targets, rows = replay.score(model.RUN)
    pairs = [(r["nmr_proxy"], float(r["nmr_fig6"])) for r in targets if r["nmr_fig6"]]
    assert len(pairs) == 3 and all(abs(a - b) < 0.01 for a, b in pairs)
    assert all(r["protocol_gap"] > 0.06 for r in targets)
    assert len(rows) == 5 * len(model.SEEDS) * len(model.ARMS)
    assert all(r["peak_low"] < r["held_peak"] < r["peak_high"] for r in targets)


def test_acquisition_holdout_and_foreign_protocol(tmp_path, monkeypatch):
    # Poison held thermometer labels, all unseen 1D peaks, and the fluorescence assay.
    t, s = model.read(replay.THERMAL), model.read(replay.AREA)
    for row in t:
        row["fluor_kcal_mol"] = "forbidden"
        if row["K"] == "293":
            row["nmr_kcal_mol"] = "9"
    for row in s:
        row["Ile93_HD2_y"] = "forbidden"
        if row["K"] == "293":
            row["Ile79_HD1_y"] = "1"
    for key, rows in (("THERMAL", t), ("AREA", s)):
        path = tmp_path / (key + ".csv")
        replay.write(path, rows)
        monkeypatch.setattr(replay, key, path)
    replay.freeze(tmp_path)
    baseline = model.read(model.RUN / "predictions.csv")
    changed = model.read(tmp_path / "predictions.csv")
    for ref, pred in zip(baseline, changed, strict=True):
        assert int(pred["held_K"]) not in json.loads(pred["train_K"])
        if pred["held_K"] == "293":
            np.testing.assert_allclose(float(ref["folded"]), float(pred["folded"]), atol=1e-12)


def test_reject_incomplete_inputs():
    with pytest.raises(ValueError):
        replay.check_rows(model.read(replay.THERMAL)[:-1])
    with pytest.raises(ValueError):
        model.fit(np.array([283, 288, 298, 298]), np.ones(4), np.ones(4), 17, "weights")
    with pytest.raises(ValueError):
        model.fit(np.array([283, 288, 298, 303]), np.ones(4), np.zeros(4), 17, "joint")


def test_predict_scoped_to_one_assay():
    for k in model.TEMPS:
        row = model.predict(k, model.PROTOCOL.copy())
        assert not row["valid_time"] and not row["valid_population"]
        assert row["status"] == "apparent_only"
        assert row["folded"] + row["unfolded"] == pytest.approx(1)
    for k, protocol in (
        (298, None),
        (300, model.PROTOCOL),
        (293, dict(model.PROTOCOL, pH=7.5)),
        (293, dict(model.PROTOCOL, system="villin")),
    ):
        row = model.predict(k, protocol)
        assert row["status"] == "abstain" and row["folded"] is row["unfolded"] is None


def test_recompute_and_reject_tampering(tmp_path, monkeypatch):
    replay.freeze(tmp_path)
    monkeypatch.setattr(model, "fit", lambda *a: pytest.fail("evaluation retrained"))
    targets, rows = replay.score(tmp_path)
    assert len(targets) == 5 and len(replay.summarize(rows)) == 9
    (tmp_path / "predictions.csv").write_text("tampered")
    with pytest.raises(ValueError, match="Frozen"):
        replay.score(tmp_path)
