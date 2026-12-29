"""Check the recorded recovery, equal budgets and independent validation."""

import json

import numpy as np

from molecular_dynamics.database.frontier.c4.v1.model import CFG, process
from molecular_dynamics.database.frontier.c4.v1.predict import digest
from molecular_dynamics.database.frontier.c4.v1.run import rows
from molecular_dynamics.database.frontier.c4.v2.recheck import BATCHES, OUTPUT
from molecular_dynamics.database.frontier.c4.v2.supplement import EXTRA, RESULT, check_predictions


def test_recovery_preserves_every_prediction_and_draw():
    old = RESULT.with_name("C4-002")
    assert (
        digest(old / "supplement.py.txt") == json.loads((old / "inputs.json").read_text())["script"]
    )
    assert rows(old / "costs.csv")[-1]["status"] == "error"
    check_predictions(RESULT)
    assert digest(old / "operator.npz") == digest(RESULT / "operator.npz")
    with np.load(old / "validation.npz") as failed, np.load(RESULT / "validation.npz") as retry:
        assert set(retry.files) == set(failed.files) | {"mu"}
        for k in failed:
            np.testing.assert_array_equal(failed[k], retry[k])
        np.testing.assert_array_equal(retry["mu"], process("triple")[-1])


def test_equal_extra_paths_and_steps():
    ledger = rows(RESULT / "costs.csv")
    for arm in ("uniform", "targeted"):
        costs = [r for r in ledger if r["phase"] == arm]
        assert [int(r["repeat"]) for r in costs] == list(range(CFG["fit_seeds"]))
        assert all(
            int(r["launches"]) == EXTRA and int(r["steps"]) == EXTRA * CFG["train_lag"]
            for r in costs
        )


def test_reference_recheck_changes_no_estimator():
    assert rows(RESULT / "intervals.csv") == rows(OUTPUT / "intervals.csv")
    assert rows(RESULT / "seeds.csv") == rows(OUTPUT / "seeds.csv")
    with np.load(RESULT / "validation.npz") as old, np.load(OUTPUT / "validation.npz") as new:
        for k in ("m", "q", "mu"):
            np.testing.assert_array_equal(old[k], new[k])
        n = CFG["test_per_origin"]
        assert new["steps"].shape == (18, BATCHES * n)
        for block in np.split(new["steps"], BATCHES, axis=1):
            assert not np.array_equal(block, old["steps"])
