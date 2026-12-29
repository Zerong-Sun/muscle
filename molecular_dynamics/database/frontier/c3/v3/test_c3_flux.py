"""Checks of entry history, residence weighting, recycling and conservative release."""

from itertools import product

import c3_flux as flux
import numpy as np
import pytest


def example(n=2):
    ctx = [(s, p, d, w) for s, p, d, w in product(range(n), range(n), (-1, 1), (0, 1)) if s != p]
    state = np.asarray(ctx)[:, 0]
    exits = (1 - np.eye(n)[state]) / (n - 1)
    return ctx, exits, state


def test_alternating_visits_time_and_flux():
    ctx, exits, state = example()
    wait = np.where(state == 0, 9, 1)
    y = flux.resolve(ctx, exits, wait)
    np.testing.assert_allclose(y["visits"], [0.5, 0.5])
    np.testing.assert_allclose(y["occupied"], [0.9, 0.1])
    np.testing.assert_allclose(y["edge"], [[0, 0.1], [0.1, 0]])
    assert y["source"] == pytest.approx(9)
    assert y["recycling"] == pytest.approx(1 / 9)
    fast = flux.resolve(ctx, exits, wait * 0.5)
    np.testing.assert_allclose(fast["occupied"], y["occupied"])
    np.testing.assert_allclose(fast["edge"], y["edge"] * 2)
    assert fast["recycling"] == pytest.approx(2 / 9)


def test_memory_alters_passage_and_prevents_pairwise_balance():
    ctx, exits, s = example(3)
    # Persistent orientation has 0.9 probability to keep moving clockwise,
    # counterclockwise orientation has a 0.4 chance of switching to clockwise.
    # Its limiting orientation frequencies are 0.8 and 0.2.
    for i, (state, prev, _, _) in enumerate(ctx):
        p = 0.9 if prev == (state - 1) % 3 else 0.4
        exits[i, (state + 1) % 3] = p
        exits[i, (state - 1) % 3] = 1 - p
    y = flux.resolve(ctx, exits, np.ones(len(s)))
    np.testing.assert_allclose(y["edge"][0], [0, 0.8 / 3, 0.2 / 3])
    # From 1 entered via 0, 0.1 returns to 0. A return to 0 from 1 sends 0.4 back.
    # The initial injection into 0 sends 0.65 to 1.
    assert y["source"] == pytest.approx(1 + 0.65 * (1 + 0.1) / (1 - 0.1 * 0.4))
    assert y["source"] * y["recycling"] == pytest.approx(1)
    assert y["source"] * y["edge"][:, 2].sum() != pytest.approx(1)
    np.testing.assert_allclose(y["hit"][s == 2], 0)


def test_malformed_inputs_do_not_publish():
    ctx, exits, state = example()
    with pytest.raises(ValueError, match="mean waits"):
        flux.resolve(ctx, exits, state)
    with pytest.raises(ValueError, match="contexts"):
        flux.resolve(ctx[:-1] + [ctx[0]], exits, state + 1)
    with pytest.raises(ValueError, match="self exit"):
        flux.resolve(ctx, exits[:, ::-1], state + 1)
    with pytest.raises(ValueError, match="nonunique"):
        flux.stationary(np.eye(2))
    ctx, exits, state = example(3)
    exits[state == 1] = [1, 0, 0]
    with pytest.raises(ValueError, match="unobserved"):
        flux.resolve(ctx, exits, state + 1)


def test_source_time_reference_is_from_independent_full_paths():
    ctx, exits, s = example()
    mean = np.where(s == 0, 9, 1)
    pred = dict(exit=exits, mean=mean, hit=mean * (s == 0))
    t = np.repeat(mean[:, None], flux.TEST, axis=1)
    raw = dict(wait=t, hit=t * (s[:, None] == 0), dest=np.repeat(1 - s, flux.TEST))
    _, _, stats = flux.compare(ctx, pred, raw)
    assert stats["source_mfpt_log"] == pytest.approx(0)
    assert stats["recycle_flux_log"] == pytest.approx(0)
    with pytest.raises(ValueError, match="prior target"):
        flux.compare(ctx, pred, dict(**{**raw, "hit": raw["hit"] * 0.5}))


def test_bootstrap_shared_pairing_and_no_clock_gate():
    systems = {"null": {"mode": "joint"}, "outside": {"mode": "exit_only"}}
    trials = [
        dict(system=case, repeat=r, **{k: 0.0004 * r for k in flux.LIMITS})
        for case in systems
        for r in range(flux.REPS)
    ]
    scores, decisions = flux.intervals(trials, systems)
    assert scores[0]["upper95"] > scores[0]["mean"]
    assert scores[0]["upper95"] == scores[-1]["upper95"]
    assert decisions[0]["synthetic_flux"] == "pass"
    assert decisions[1]["failed"] == "v2_no_clock"
    trials[0]["edge_log"] = 20
    _, decisions = flux.intervals(trials, systems)
    assert decisions[0]["synthetic_flux"] == "withhold"
    assert decisions[0]["failed"] == "edge_log"
    with pytest.raises(ValueError, match="incomplete"):
        flux.intervals(trials[1:], systems)


def test_archive_hash_required():
    with pytest.raises(ValueError, match="changed input"):
        flux.load("manifest.json", "0" * 64, {})
