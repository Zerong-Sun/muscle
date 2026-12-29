"""D1-B02 regression checks without opening any sealed target."""

import json

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v2.endpoints import predict, score

OUT = predict.HERE / predict.ID


def test_public_prediction_sources(monkeypatch):
    visited = []
    digest = predict.panel.sha

    def inspect(path):
        visited.append(path)
        assert "sealed" not in path.parts and path.name != "judge.py"
        if predict.B3 in path.parents:
            assert path.parent.name == "public"
        return digest(path)

    monkeypatch.setattr(predict.panel, "sha", inspect)
    assert predict.current() == json.loads((OUT / "freeze.json").read_text())["inputs"]
    starts = [p for p in visited if p.parent.name == "public"]
    assert len(starts) == 12
    a = np.load(starts[0])
    encoded = predict.anonymous(a)
    np.testing.assert_array_equal(encoded[:, 5:], np.full((len(a), 20), 0.05))


def test_batch_counts_and_geometry():
    proof = json.loads((OUT / "receipt.json").read_text())
    assert score.check_inputs(OUT) == proof["source"]
    predict.panel.check(OUT, proof["files"])
    rows = predict.panel.read(OUT / "scores.csv")
    assert len(rows) == 12 * 2 * 4 * 3
    with np.load(OUT / "predictions.npz") as arrays:
        assert len(arrays.files) == len(rows)
        for r in rows:
            key = "__".join(r[k] for k in ("case", "method", "arm", "seed"))
            x = arrays[key].astype(float)
            assert score.valid_geometry(x).sum() == int(r["valid"])
    assert sum(int(row["valid"]) for row in rows) == 9215
    assert not any(int(row["events"]) or int(row["invalid_events"]) for row in rows)


def test_exact_limits_and_case_denominator():
    assert score.exact(0, 8) == pytest.approx((0, 1 - 0.025 ** (1 / 8)))
    assert score.exact(1, 1) == pytest.approx((0.025, 1))
    with pytest.raises(ValueError):
        score.exact(0, 0)
    rates = predict.panel.read(OUT / "rates.csv")
    counts = {(r["batch"], r["kind"]): int(r["cases"]) for r in rates}
    assert counts["new7", "positive"] == 5 and counts["new7", "control"] == 2
    assert counts["all", "positive"] == 8 and counts["all", "control"] == 4
    for r in rates:
        assert int(r["frames"]) == int(r["cases"]) * 96
        assert float(r["hi95"]) == pytest.approx(1 - 0.025 ** (1 / int(r["cases"])))


def test_malformed_input_rejected():
    with pytest.raises(ValueError):
        score.valid_geometry(np.full((32, 8, 3), np.nan))
    x = np.zeros((32, 8, 3))
    x[:, :, 0] = np.arange(8) * 0.38
    assert score.valid_geometry(x).all()
    x[1, 3] = x[1, 2]
    assert score.valid_geometry(x).sum() == 31
