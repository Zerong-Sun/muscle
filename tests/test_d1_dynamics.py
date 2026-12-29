"""D1 observed exit forecast. No MD, network or GPU."""

import csv
import json
from collections import defaultdict

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.replay_check import compare_outputs
from molecular_dynamics.database.frontier.d1.v2.dynamics import experiment, predict, score

RUN = predict.DEFAULT


def read(name):
    with (RUN / name).open() as f:
        return list(csv.DictReader(f))


def test_gate():
    r = next(r for r in experiment.sources.records() if r["record_id"] == "internal/1ha8A00/ref1")
    with experiment.CLASS.open() as f:
        item = next(a for a in csv.DictReader(f) if a["root_id"] == r["domain"])
    experiment.validate(r, item, 1)
    for changed in (
        dict(valid_time=False),
        dict(continuous=False),
        dict(bias="unknown"),
        dict(kind="contacts"),
        dict(frame_steps=r["frame_steps"][::-1]),
        dict(temperature_K=450),
        dict(root_id="1gcyA02"),
        dict(coordinate_unit="angstrom"),
        dict(save_interval_ps=1.0),
        dict(valid_population=True),
    ):
        with pytest.raises(ValueError):
            experiment.validate({**r, **changed}, item, 1)


def test_censoring():
    # Pair 1 never exits. Pair 2 enters on the final frame, with zero followup.
    y = np.array([[1, 0, 0], [0, 0, 0], [2, 0, 0], [0, 0, 1]])
    events = score.spells(y)
    np.testing.assert_array_equal(
        events, [[0, 0, 1, 1], [0, 1, 3, 2], [0, 3, 4, 0], [1, 0, 4, 0], [2, 0, 4, 1], [2, 4, 4, 0]]
    )
    assert (events[:, 2] - events[:, 1]).sum() == y.size


def test_distribution():
    table = np.tile([0.5, 0.2, 0.3], (predict.PROFILES, 1))
    table[1] = [0.25, 0.5, 0.25]
    p, mean = predict.distribution(table, np.array([0, 1]), np.array([0, 1]), 2)
    np.testing.assert_allclose(p.sum(-1), 1.0)
    np.testing.assert_allclose(p[0, 1], [0.125, 0.45, 0.425])
    np.testing.assert_allclose(mean, [1.5, 1.25])


def test_no_future_in_profiles():
    d = np.array([[0.77], [0.87], [0.86], [0.79], [0.91]])
    args = (np.array([0.72]), np.array([True]))
    x, y, start = experiment.intervals(d, *args)
    np.testing.assert_array_equal(y[:, 0], [2, 0, 1, 2])
    np.testing.assert_array_equal(start[:, 0], [0, 1, 1, 3, 4])
    for n in range(1, len(d)):
        np.testing.assert_array_equal(predict.labels(d[:n], *args)[0], x[:n])


def test_budgets_and_same_frames():
    frozen = json.loads((RUN / "freeze.json").read_text())
    parts = frozen["folds"]
    assert parts["2.60.40"]["test"] == ["1gcyA02", "1kwgA03"]
    for fold, p in parts.items():
        assert set(p["test"]).isdisjoint(p["train"])
        assert all(frozen["domains"][d]["fold"] != fold for d in p["train"])
    jobs = {r["job"]: r for r in read("jobs.csv")}
    assert len(jobs) == 72
    budgets, hashes = defaultdict(set), defaultdict(set)
    for r in jobs.values():
        k = (r["fold"], r["stride"], r["seed"])
        budgets[k].add(
            tuple(
                r[f]
                for f in (
                    "examples",
                    "acquisition_s",
                    "preparation_s",
                    "params",
                    "updates",
                    "batch",
                    "train",
                    "test",
                )
            )
        )
    assert all(len(s) == 1 for s in budgets.values())
    for r in read("orders.csv"):
        j = jobs[r["job"]]
        assert r["domain"] in j["train"].split("|")
        order = list(map(int, r["order"].split()))
        assert sorted(order) == list(range(int(r["frames"])))
        assert (order != sorted(order)) == (j["arm"] == "G5-time")
        hashes[j["stride"], r["domain"], r["replica"]].add(r["static_sha256"])
    assert len(hashes) == 20 and all(len(s) == 1 for s in hashes.values())


def test_tables_and_inference():
    with np.load(RUN / "tables.npz") as p, np.load(RUN / "weights.npz") as w:
        assert len(p.files) == len(w.files) == 72
        for job in p.files:
            arm = job.split("__")[2]
            np.testing.assert_allclose(p[job], experiment.softmax(experiment.design(arm) @ w[job]))
            np.testing.assert_allclose(p[job].sum(1), 1.0)
    p = json.loads((predict.HERE / "example.json").read_text())["prediction"]
    with np.load(experiment.DATA) as z:
        a = z["1ha8A00_initial"]
        history = z["1ha8A00_refs"][0, :5]
    result = predict.predict_exit("1ha8A00", a, history, 0, 37)
    for k, v in p.items():
        if isinstance(v, (float, list)):
            np.testing.assert_allclose(v, result[k])
        else:
            assert result[k] == v
    assert result["entry_known"] and not result["valid_state_clock"]
    assert not result["valid_population"]
    with pytest.raises(ValueError):
        predict.predict_exit("1ha8A00", a, history * 10, 0, 37)
    with pytest.raises(ValueError):
        predict.predict_exit("1ha8A00", a, history, 0, 1)


def test_replay(tmp_path):
    receipt = json.loads((RUN / "receipt.json").read_text())
    experiment.check(RUN, {"freeze.json": receipt["freeze"]})
    dest = tmp_path / "results"
    experiment.evaluate(RUN, dest)
    compare_outputs(
        RUN / "results",
        dest,
        receipt["scores"],
        {
            "scores.csv": score.NAMES,
            "summary.csv": score.NAMES,
            "domains.csv": {"mean", "lo95", "hi95"},
            "paired.csv": {"delta", "lo95", "hi95", "upper95_simultaneous"},
            "failures.csv": {"delta"},
        },
    )
    parts = json.loads((RUN / "freeze.json").read_text())["folds"]
    order = [d for p in parts.values() for d in p["test"]]
    np.testing.assert_allclose(score.draws(parts, order).sum(1), 1.0)
    for row in read("results/events.csv"):
        assert int(row["exits"]) + int(row["right_censored"]) == int(row["known_entry"])
        assert int(row["at_risk_intervals"]) <= int(row["intervals"])
    primary = [
        r for r in read("results/paired.csv") if r["baseline"] == "G5-time" and r["stride"] == "1"
    ]
    assert len(primary) == 4 and all(r["joint_pass"] == "0" for r in primary)
    direction = next(r for r in primary if r["metric"] == "direction_nll")
    assert float(direction["lo95"]) < 0 < float(direction["hi95"])
