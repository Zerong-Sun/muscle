"""Tests of the locked budgets, held-out inference and D1 decision rule."""

import json

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v1 import model, panel
from molecular_dynamics.database.frontier.d1.v2 import inference as api
from molecular_dynamics.database.frontier.d1.v2.correlated import OLD, generate, noise
from molecular_dynamics.database.frontier.d1.v2.transfer import predict
from molecular_dynamics.database.frontier.d1.v2.transfer.score import response

E = api.TRANSFER


def test_budget():
    jobs = panel.read(E / "fit/jobs.csv")
    for arm in panel.ARMS[1:]:
        sub = [r for r in jobs if r["arm"] == arm and r["seed"] == "17"]
        cap = float(sub[0]["cap_s"])
        assert sum(float(r["probability"]) for r in sub) == pytest.approx(1)
        assert sum(
            float(r["probability"]) * float(r["acquisition_s"]) for r in sub
        ) == pytest.approx(cap)
        assert all(float(r["acquisition_s"]) <= cap for r in sub if r["label"].endswith("-cap"))
        assert {int(r["slots"]) for r in sub if r["label"] == arm} == {40}
    assert {(r["parameters"], r["updates"], r["generated"]) for r in jobs} == {("150", "128", "32")}


def test_stationary_transport_and_equivariance():
    seq, a = predict.templates()["1ha8A00"]
    z = np.random.default_rng(2).normal(size=(16000, 6, 3))
    y = noise(a[:6], z)
    assert np.max(abs(np.var(y, axis=0) - 1)) < 0.05
    g = np.einsum("nik,ikj->nij", y, model.basis(a[:6]))
    assert (g[:, 1:] * g[:, :-1]).mean() == pytest.approx(0.5, abs=0.015)
    np.testing.assert_allclose(noise(a[:6], z[:10], 0), z[:10], atol=2e-14)
    with pytest.raises(ValueError):
        noise(a[:6], z[:10], 1)
    w = np.load(OLD / "weights.npz")["1.10.10__G2__17"]
    R = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])

    def run(x):
        return generate(x, model.encode(x, seq), w, 17)

    np.testing.assert_allclose(run(a) @ R + 3, run(a @ R + 3), atol=1e-10)


def test_sequence_input_is_isolated(tmp_path):
    seq = E / "input/sequences.json"
    predict.emit(E / "fit", seq, tmp_path / "isolated")
    assert panel.sha(tmp_path / "isolated/predictions.npz") == panel.sha(
        E / "sequence/predictions.npz"
    )
    with np.load(E / "sequence/predictions.npz") as saved:
        for d, s in json.loads(seq.read_text()).items():
            x = api.protein(d, s, 320, api.LOCAL)
            assert x["transition"] is None and x["population"] is None
            np.testing.assert_array_equal(x["coordinates_nm"], saved[d + "__320__G2__17"])


def test_legal_inputs_and_no_default_time():
    q = json.loads((E / "input/sequences.json").read_text())
    with np.load(E / "input/prepared.npz") as starts, np.load(E / "start/predictions.npz") as saved:
        for d, s in q.items():
            x = api.protein(d, s, 348, api.LOCAL, start=starts[d])
            assert not x["equilibrium_valid"] and not x["state_clock_valid"]
            np.testing.assert_array_equal(x["coordinates_nm"], saved[d + "__348__G2__17"])
            for protocol, kelvin, seq, start in [
                (dict(api.LOCAL, unit="A"), 348, s, starts[d]),
                (api.LOCAL, 300, s, starts[d]),
                (api.LOCAL, 320, s[::-1], starts[d]),
                (api.LOCAL, 320, s, starts[d] * 10),
            ]:
                with pytest.raises(ValueError):
                    api.protein(d, seq, kelvin, protocol, start=start)


def test_observed_event_is_not_an_equilibrium_state():
    with np.load(OLD / "panel.npz") as inputs, np.load(panel.ARCHIVE) as archive:
        d = "1ha8A00"
        result = api.protein(
            d,
            str(inputs[d + "_seq"]),
            320,
            api.LOCAL,
            start=inputs[d + "_A"],
            prefix=archive[d + "_refs"][0, :5],
            pair=(0, 37),
        )
        assert result["transition"]["task"] == "observed_distance_band_only"
        assert result["population"] is None and not result["transition"]["valid_state_clock"]
        x = np.load(OLD / "predictions.npz")[d + "__G2__17"]
        np.testing.assert_allclose(x, result["coordinates_nm"], atol=1e-6)


def test_matched_observation_and_joint():
    assert (
        api.apparent_population(293, dict(api.nmr.PROTOCOL, pH=6))["apparent"]["status"]
        == "abstain"
    )
    proxy = api.apparent_population(293, api.nmr.PROTOCOL)
    assert proxy["population"] is None and proxy["apparent"]["status"] == "apparent_only"
    result = api.synthetic(1.5)
    assert sum(result["population"]) == pytest.approx(1.0)
    assert result["events"] and len(result["poses"]) == 3
    raw = api.synthetic(1.5, "count/G5-raw/1021")
    assert raw["events"] is None and raw["population"] is None


def test_response_is_paired_by_velocity():
    d = "1rquA01"
    a = np.load(E / "input/prepared.npz")[d]
    x, y = [np.stack([np.load(E / d / f"{t}_{i}.npz")["xyz"] for i in (1, 2)]) for t in (320, 348)]
    err = response(a, x[0], y[0], x, y)
    np.testing.assert_allclose(err[0], 0, atol=1e-14)
    assert err[1].sum() > 0


def test_primary_decision():
    rows = panel.read(E / "results/paired.csv")
    for axis, condition in [("family", "320"), ("topology", "320"), ("all", "348")]:
        for suffix in ("", "-matched", "-cap"):
            records = [
                r
                for r in rows
                if r["axis"] == axis
                and r["mode"] == "start"
                and r["condition"] == condition == r["base_condition"]
                and r["candidate"] == "G2" + suffix
                and r["baseline"] == "G1" + suffix
            ]
            assert len(records) == 4 and all(r["pass_all"] == "0" for r in records)
            by = {r["metric"]: r for r in records}
            assert float(by["near_new_mae"]["delta"]) > 0
            assert float(by["rmsf_mae_nm"]["delta"]) < 0
