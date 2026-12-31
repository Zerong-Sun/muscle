"""No OpenMM needed. Rebuild both probability directions and challenge the V30 log."""

import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def audit():
    path = sys.path
    sys.path = [str(HERE), *path]
    try:
        yield importlib.import_module("audit30")
    finally:
        sys.path = path


def test_protocol_and_archived_audit(audit):
    audit.main(30, True)
    entries, _ = audit.audit(30)
    c, g = entries[-2:]
    assert (c["accepted"], g["accepted"]) == (24, 0)
    assert (g["initial_closed"], g["initial_middle"], g["initial_open"]) == (8, 4, 12)
    assert g["mean_retained_nm"] == 0 and g["conditional_move_nm"] is None
    assert all(row["accepted_cross"] == row["proposed_cross"] == 0 for row in entries)


def test_independent_seed_and_hastings(audit):
    for n, d in enumerate(audit.f.DOMAINS):
        folder = HERE / "results" / d
        rows = audit.rows(folder / "shots.csv")
        with np.load(folder / "states.npz") as z:
            for row, x in zip(rows, z["profiles"], strict=True):
                idx = int(row["id"])
                rng = np.random.default_rng([2026123120, n, idx])
                assert rng.integers(1, 2147483647) == row["seed"]

                def open_prob(q):
                    return 0.25 + 0.5 / (1 + np.exp((q.sum() / 3 - 0.8) / 0.07))

                sgn = 1 if rng.random() < open_prob(x[0]) else -1
                assert rng.random() == row["u"] and sgn * row["arm"] == row["sign"]
                q = open_prob(x[0]) if sgn == 1 else 1 - open_prob(x[0])
                r = 1 - open_prob(x[-1]) if sgn == 1 else open_prob(x[-1])
                if not row["arm"]:
                    q = r = 0.5
                loga = min(0.0, -row["dh"] / (0.00831446261815324 * 320) + np.log(r) - np.log(q))
                np.testing.assert_allclose(
                    [q, r, loga], [row["q"], row["r"], row["log_alpha"]], rtol=0, atol=1e-11
                )


def test_tampering_with_reverse_seed_energy_or_move_is_detected(audit):
    p = HERE / "results/1e8rA00"
    row = audit.rows(p / "shots.csv")[1]
    with np.load(p / "states.npz") as z:
        profile = z["profiles"][1]
    seed, sign, u = audit.f.choose("1e8rA00", 0, profile[0])
    for key in ("r", "q", "seed", "work", "k1", "move_nm", "back_nm", "accept", "accepted_cross"):
        forged = row.copy()
        forged[key] += 1.0
        with pytest.raises(AssertionError):
            audit.trace_decision(forged, profile, 0, 1, seed, sign, u)


def test_real_core_changes_exclude_middle_and_rejection(audit):
    samples = audit.rows(HERE / "results/1e8rA00/shots.csv")[:6].copy()
    samples["arm"] = 1
    samples["source"] = [1, -1, 1, 0, 1, -1]
    samples["end"] = [-1, 1, 0, 1, -1, 0]
    samples["accept"] = [1, 1, 1, 1, 0, 0]
    samples["accepted_cross"] = [1, 1, 0, 0, 0, 0]
    states = np.column_stack([samples["source"], samples["end"]])
    stats = audit.summarize(
        "synthetic", 1, samples, states, dict(setup_s=0.0, shared_s=0.0, archive_and_control_s=0.0)
    )
    assert stats["closed_to_open"] == stats["open_to_closed"] == 1
    assert stats["proposed_cross"] == 3 and stats["accepted_cross"] == 2
