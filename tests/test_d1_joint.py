"""Joint synthetic D1 checks. No biological observations or hidden structures."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.replay_check import compare_outputs, compare_prediction
from molecular_dynamics.database.frontier.d1.v2.joint import fit, model, process, score


def rows(name):
    with (fit.RUN / name).open(newline="") as f:
        return list(csv.DictReader(f))


def test_occupation_and_transition_match_at_all_conditions():
    for c in (*process.TRAIN, *process.TEST):
        _, p, h, q = process.truth(c)
        kernel = process.transition(h, q)
        stationary = (1 / h).ravel()
        stationary /= stationary.sum()
        np.testing.assert_allclose(kernel.sum(1), 1)
        np.testing.assert_allclose(stationary @ kernel, stationary)
        np.testing.assert_allclose(stationary.reshape(3, 2).sum(1), p)
    for c in process.TEST:
        with pytest.raises(ValueError):
            process.draw(11, c, 1)


def test_censoring_entry_sign_and_time_shuffle():
    x = np.zeros((2, process.TICKS + 1), int)
    x[0, 2:] = 1
    n, k, w = process.counts(x, np.array([0, 1]))
    assert n.sum() == 2 * process.TICKS
    assert n[0, 0] == 2 and n[0, 1] == process.TICKS and n[1, 1] == process.TICKS - 2
    assert k.sum() == w.sum() == 1 and w[0, 0] == 1
    batch = process.draw(model.SEEDS[0], 0.0, 144)
    a, b = batch["paths"], batch["shuffled"]
    np.testing.assert_array_equal(a[:, 0], b[:, 0])
    np.testing.assert_array_equal(np.sort(a, 1), np.sort(b, 1))
    assert not np.array_equal(a, b)


def test_matched_costs_initialization_and_losses():
    jobs = rows("jobs.csv")
    assert len(jobs) == 2 * len(model.FEES) * len(model.SEEDS) == 144
    for seed in model.SEEDS:
        assert len({j["initial_sha256"] for j in jobs if int(j["seed"]) == seed}) == 1
    losses = rows("loss.csv")
    assert len(losses) == len(jobs) * 5
    for j in jobs:
        k = "packets" if j["budget"] == "count" else "total_units"
        assert int(j[k]) == model.MATCH[j["budget"]] * len(process.TRAIN)
        assert int(j["parameters"]) == 63 and int(j["updates"]) == 160
        if j["time"] == "True":
            assert int(j["ticks"]) == int(j["packets"]) * process.TICKS
            assert 0 < int(j["no_exit"]) <= int(j["censored_final"])
        last = next(r for r in losses if r["job"] == j["job"] and r["step"] == "160")
        for flag, field in zip(
            ("structure", "population", "experiment", "time"),
            ("structure_mse", "population_ce", "experiment_mse", "censored_nll"),
            strict=True,
        ):
            assert bool(last[field]) == (j[flag] == "True")


def test_disabled_labels_and_precise_counterfactuals():
    entries = score.checked(fit.RUN)
    for seed in model.SEEDS:

        def get(arm, seed=seed):
            return entries[f"count/{arm}/{seed}"]

        for i in (0, 1):
            assert get("G4")[i]["poses"] == get("G5-time")[i]["poses"] == get("G3")[i]["poses"]
            assert (
                get("G4")[i]["population"]
                == get("G5-time")[i]["population"]
                == get("G3")[i]["population"]
            )
            assert get("G4")[i]["events"] != get("G5-time")[i]["events"]
            assert get("G2")[i]["poses"][:2] == get("G5-raw")[i]["poses"][:2]
            assert get("G1")[i]["poses"][2] is None
            assert get("G0")[i]["poses"][1] is None


def test_offline_inference_replays_predictions_and_refuses_unseen_range():
    checkpoints = json.loads((fit.RUN / "models.json").read_text())
    predictions = score.checked(fit.RUN)
    for key, checkpoint in checkpoints.items():
        seed = int(key.split("/")[-1])
        for c, row in zip(process.TEST, predictions[key], strict=True):
            compare_prediction(row, model.predict(checkpoint, c, seed), key)
    with pytest.raises(ValueError):
        model.predict(checkpoints[key], 2.0, seed)


def test_scores_verified_and_tampered_output_rejected(tmp_path):
    receipt = json.loads((fit.RUN / "receipt.json").read_text())
    assert fit.file_hash(fit.RUN / "freeze.json") == receipt["freeze"]
    assert fit.file_hash(Path(score.__file__)) == receipt["score"]
    dest = tmp_path / "results"
    score.score(fit.RUN, dest)
    metrics = {
        "geometry_mae",
        "coordinate_coverage90",
        "coordinate_width",
        "population_tv",
        "rare_mae",
        "held_forward_mae",
        "unmatched_mass",
        "joint_tv",
        "response_tv",
        "censored_nll",
        "direction_tv",
        "log_wait_mae",
        "wait_coverage90",
        "wait_width",
        "lag1_tv",
        "survival1_mae",
        "lag4_tv",
        "survival4_mae",
        "lag16_tv",
        "survival16_mae",
    }
    compare_outputs(
        fit.RUN / "results",
        dest,
        receipt["files"],
        {"scores.csv": metrics, "intervals.csv": {"mean", "lo95", "hi95"}},
    )
    (tmp_path / "freeze.json").write_text(json.dumps({"files": {"predictions.json": "tampered"}}))
    (tmp_path / "predictions.json").write_text("[]")
    with pytest.raises(ValueError, match="Changed forecast input"):
        score.checked(tmp_path)
