"""Independent checks of the D1 synthetic harness, without any empirical labels."""

import json

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v1.synthetic import experiment as ex


def test_edge_occupancy_and_clock_nonidentifiability():
    # Build the per-tick propagator independently of the simulator.
    for c, h in enumerate(ex.HAZARD):
        transition = np.diag(1 - h.ravel())
        for i, d in np.ndindex(3, 2):
            q = ex.CW[c, i, d]
            transition[2 * i + d, 2 * ((i + 1) % 3) + 1] += h[i, d] * q
            transition[2 * i + d, 2 * ((i - 1) % 3)] += h[i, d] * (1 - q)
        p = (1 / h.ravel()) / (1 / h).sum()
        np.testing.assert_allclose(p @ transition, p)
        np.testing.assert_allclose(p.reshape(3, 2).sum(1), ex.occupancy(ex.HAZARD)[c])
    np.testing.assert_allclose(ex.occupancy(ex.HAZARD / 2), ex.occupancy(ex.HAZARD))


def test_censoring_and_entry_change():
    paths = np.array([[[1, 1, 2, 2, 2]], [[2, 2, 2, 2, 2]]])
    n, k, w = ex.counts(paths, np.array([[0], [1]]))
    assert n[0, 1, 0] == 2 and n[0, 2, 1] == 2 and n[1, 2, 1] == 4
    assert k[0, 1, 0] == w[0, 1, 0] == k.sum() == w.sum() == 1
    assert n.sum() == 8
    assert not k[1].any()  # An entire observation without an exit still contributes.


def test_shuffle_preserves_each_path_and_start():
    x, entry = ex.draw(ex.SEEDS[0], 1, 128)
    y = ex.shuffle(x, ex.SEEDS[0])
    np.testing.assert_array_equal(x[..., 0], y[..., 0])
    np.testing.assert_array_equal(np.sort(x, axis=2), np.sort(y, axis=2))
    assert ex.counts(y, entry)[1].sum() > ex.counts(x, entry)[1].sum()


def test_frozen_scores_masks_and_tamper(tmp_path):
    ex.freeze(tmp_path, [])
    rows = ex.evaluate(tmp_path, [])
    assert len(rows) == len(ex.ARMS) * len(ex.SEEDS)
    for seed in ex.SEEDS:
        pair = {r["arm"]: r for r in rows if r["seed"] == seed}
        assert pair["G3"]["nll_tick"] is None
        assert pair["G3"]["state_tv"] == pair["G4"]["state_tv"] == pair["G5-time"]["state_tv"]
        for key in ("nll_tick", "exit_tv", "survival_mae"):
            assert pair["G4"][key] < pair["G5-time"][key]
            assert pair["G4"][key] < pair["G4-no-entry"][key]
    predictions = tmp_path / "predictions.json"
    models = json.loads(predictions.read_text())
    predictions.write_text(json.dumps(models[:-1]))
    with pytest.raises(ValueError, match="Archive mismatch"):
        ex.evaluate(tmp_path, [])
