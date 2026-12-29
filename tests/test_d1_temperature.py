"""Held-out temperature audit from the packed observations. No HDF5 or remote access."""

import csv
import json

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v2.temperature import experiment as e

RUN = e.DEFAULT


def test_temperature_split():
    lock = json.loads((RUN / "freeze.json").read_text())
    assert lock["train"] == [320, 348, 379] and lock["test"] == [413, 450]
    assert "test.npz" not in lock["files"]
    assert "predictions.npz" in lock["files"]
    with np.load(RUN / "train.npz") as train, np.load(RUN / "test.npz") as test:
        for r in e.records():
            d = r["domain"]
            assert train[d].shape[:3] == (3, 5, 200)
            assert test[d].shape[:3] == (2, 5, 200)
            assert (train[d + "_pairs"][:, 2] < 0.95).all()
            with pytest.raises(ValueError):
                e.fit(test[d], 17, True)


def test_full_budget_retraining_and_controls():
    with (
        np.load(RUN / "train.npz") as train,
        np.load(RUN / "predictions.npz") as pred,
        np.load(RUN / "weights.npz") as weights,
    ):
        for r in e.records():
            d = r["domain"]
            pair = train[d + "_pairs"]
            bits = np.unpackbits(train[d], axis=-1, count=len(pair))
            for arm in e.ARMS[:2]:
                w = e.fit(bits, 17, arm == "conditioned")
                k = e.name(d, 200, 17, arm)
                np.testing.assert_allclose(w, weights[k], atol=1e-12)
                assert np.count_nonzero(w[1]) > 0 if arm == "conditioned" else not w[1].any()
            for n in e.BUDGET:
                for s in e.SEEDS:
                    p = {a: pred[e.name(d, n, s, a)] for a in e.ARMS}
                    np.testing.assert_array_equal(p["conditioned"], p["swapped"][::-1])
                    np.testing.assert_array_equal(p["constant"][0], p["constant"][1])
                    np.testing.assert_array_equal(p["static"][0], pair[:, 2] < 0.8)
                    np.testing.assert_allclose(p["last"][0], bits[-1, :, :n].mean((0, 1)))
                    assert e.cost(n, "conditioned") == e.cost(n, "constant") == 15 * n


def test_resampling_uses_complete_paths():
    rng = np.random.default_rng(7)
    p, y = rng.random((3, 2, 11)), rng.random((2, 5, 11))
    native = np.arange(11) < 6
    reps = rng.integers(5, size=(4, 2, 5))
    seeds = rng.integers(3, size=(4, 3))
    out = e.boot(p, y, native, reps, seeds)
    for k, ids in enumerate(reps):
        answers = np.stack([sample[idx] for sample, idx in zip(y, ids, strict=True)])
        diff = np.abs(p[seeds[k], :, None, :] - answers[None])
        response = np.diff(answers.mean(1), axis=0)[0]
        delta = p[seeds[k], 1] - p[seeds[k], 0]
        np.testing.assert_allclose(
            out[k],
            [diff[..., native].mean(), diff[..., ~native].mean(), np.abs(delta - response).mean()],
        )


def test_replay():
    e.verify(RUN)
    with (RUN / "results/paired.csv").open() as f:
        global_rows = [r for r in csv.DictReader(f) if r["domain"] == "ALL"]
    assert len(global_rows) == 3 and all(r["joint_pass"] == "0" for r in global_rows)
