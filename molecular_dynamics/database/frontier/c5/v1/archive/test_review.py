"""Archived clocks, scoring direction and independent reference checks."""

from collections import Counter, defaultdict

import numpy as np
import pytest

from molecular_dynamics.database.frontier.c5.v1.archive import review


def test_disallow_budget_only_pair():
    log = dict(
        seed=7, steps=800, pilot_steps=40, per_state=[160, 240, 200, 200], temperature_K=[320] * 20
    )
    with pytest.raises(ValueError, match="adaptive clock"):
        review.schedule(log, [], [])
    log["per_state"] = [200] * 4
    assert review.schedule(log, [], [])[1] == [72, 104, 136, 168, 200]


def test_wrong_velocity_or_shifted_observations():
    log = dict(seed=19, k=4, steps_per_start=1000, steps=4000)
    prep = [dict(i=i, velocity_seed=191 + i) for i in range(4)]
    states = [dict(i=i, step=s, ps=0.002 * s) for i in range(4) for s in range(600, 1001, 100)]
    assert review.schedule(log, states, prep)[-1] == "logged"
    prep[2]["velocity_seed"] += 1
    with pytest.raises(ValueError, match="velocity"):
        review.schedule(log, states, prep)
    prep[2]["velocity_seed"] -= 1
    states[3]["step"] += 1
    with pytest.raises(ValueError, match="frame clock"):
        review.schedule(log, states, prep)


def test_do_not_score_reference_against_self():
    with pytest.raises(ValueError, match="duplicated"):
        list(review.window("villin", np.zeros((35, 3)), np.zeros((2, 20, 35, 3))))


def test_archival_pairs_and_decomposition():
    data = review.analyze()
    assert Counter(r["cohort"] for r in data["runs"]) == {
        "villin_generation": 3,
        "villin_internal": 2,
        "five_internal": 10,
    }
    differences = defaultdict(dict)
    for r in data["paired"]:
        if r["contrast"] == "half_minus_full":
            assert r["repeat"].split("_vs_")[0] != r["repeat"].split("_vs_")[1]
            assert r["control_ps"] == 2 * r["variant_ps"] == r["reference_ps"]
            if r["metric"] == "rmsf_mae_nm":
                assert r["control"] > 0
        else:
            assert r["control_ps"] == r["variant_ps"]
            differences[(r["system"], r["repeat"], r["metric"])][r["contrast"]] = r["delta"]
    assert len(differences) == 15 * 4
    for values in differences.values():
        assert values["archived"] == pytest.approx(values["equal_weights"] + values["weight_only"])
