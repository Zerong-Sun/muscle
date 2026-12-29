"""Fixed independent spells and interval-censored order statistics for conditional medians."""

import json
import math
import sys
from functools import cache
from pathlib import Path

V1 = Path(__file__).resolve().parents[2] / "v1"
sys.path.insert(0, str(V1))
import experiment  # noqa: E402

CFG = json.loads((V1 / "protocol.json").read_text())


@cache
def rank(n, alpha):
    """One-based rank. A two-tailed interval per state, two states by union bound."""
    cumulative = 0
    r = 0
    for j in range(n // 2):
        cumulative += math.comb(n, j)
        if cumulative / (2**n) > alpha / 4:
            break
        r = j + 1
    return r


def bound(logs, side, slots, alpha=0.05):
    """Replace unseen slots by [3, infinity], unfinished by [last elapsed + 1, infinity]."""
    # Among eligible visits, ordering by confirmation time uses no exit information.
    # Break simultaneous confirmations by replica index, never by duration.
    eligible = [
        (e["confirmed"], i, e)
        for i, log in enumerate(logs)
        for e in log
        if e["state"] == side and not e["left_censored"]
    ]
    observed = sorted(eligible, key=lambda x: x[:2])[:slots]
    lower = [3] * (slots - len(observed))
    upper = [math.inf] * (slots - len(observed))
    for _, _, event in observed:
        censored = event["right_censored"]
        lower.append(event["duration"] + int(censored))
        upper.append(math.inf if censored else event["duration"])
    r = rank(len(lower), alpha)
    if not r:
        return None, None
    lo, hi = sorted(lower)[r - 1], sorted(upper)[-r]
    return (int(lo), int(hi)) if math.isfinite(hi) else (None, None)


def predict(q, slot_counts, alpha):
    """No truth labels or model parameters. Use the same v1 primary observation rules."""
    _, logs, life, report = experiment.measure(q, True, CFG["primary"], CFG)
    states = []
    for s, row in enumerate(life):
        complete = [
            e["duration"]
            for log in logs
            for e in log
            if e["state"] == s and not e["left_censored"] and not e["right_censored"]
        ]
        states.append(
            dict(
                state=s,
                completed=len(complete),
                right_only=sum(
                    e["state"] == s and e["right_censored"] and not e["left_censored"]
                    for log in logs
                    for e in log
                ),
                naive=sorted(complete)[(len(complete) - 1) // 2] if complete else None,
                km=row["dwell"],
                low=row["dwell_low"],
                high=row["dwell_high"],
                relax=row["relaxation"],
                ratio_low=row["ratio_low"],
                ratio_high=row["ratio_high"],
                **{f"k{k}": bound(logs, s, k, alpha) for k in slot_counts},
            )
        )
    return dict(
        frames=q.shape[1],
        replicas=len(q),
        passed=report["passed"],
        failures=report["failures"],
        states=states,
    )
