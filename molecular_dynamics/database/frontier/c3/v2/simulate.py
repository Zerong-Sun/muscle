"""Use one released C3 v2 replicate. No access to the scenario map or reference data."""

import argparse
import json

import numpy as np
from design import ARCHIVE, UNIT, VERSION
from process import draw

from archive import sha


def simulate(doc, case, repeat, entry, age, *, steps=1, seed=0, unit=UNIT):
    def reject(reason):
        return dict(mode="abstain", next_state=None, waiting_time=None, reason=reason)

    if (
        doc.get("schema") != VERSION
        or doc.get("unit") != UNIT
        or unit != UNIT
        or doc.get("valid_physical_time") is not False
    ):
        return reject("scope_or_unit")
    if case not in doc["systems"]:
        return reject("unknown_scenario")
    group = doc["systems"][case]
    if not isinstance(repeat, int) or not 0 <= repeat < len(group["trials"]):
        return reject("unknown_trial")
    if age is None or not np.isfinite(age) or not 0 <= age <= doc["age_max"]:
        return reject("unsupported_age")
    if not isinstance(steps, int) or steps < 1:
        return reject("invalid_step_count")
    ctx = group["contexts"]
    if entry is None or list(entry) not in ctx:
        return reject("unsupported_entry")
    trial = group["trials"][repeat]
    idx = ctx.index(list(entry))
    r = np.random.default_rng(seed)
    if group["mode"] == "exit_only":
        if age != 0 or steps != 1:
            return reject("only_next_exit_at_entry")
        prob = trial["exit"][idx]
        return dict(
            mode="exit_only",
            id=trial["id"],
            next_state=int(r.choice(len(prob), p=prob)),
            waiting_time=None,
            reason=group["failures"],
        )
    if group["mode"] != "joint" or group["failures"]:
        return reject(group["failures"])
    rates, cuts = np.array(trial["rates"]), np.array(trial["cuts"])
    events = []
    elapsed = 0.0
    for _ in range(steps):
        t, j = draw(r, rates, cuts, np.array([idx]), np.array([age]))
        elapsed += float(t[0])
        dest = int(j[0])
        events.append(
            dict(
                entry=ctx[idx],
                age=age,
                estimated_cut=cuts[idx] or None,
                next_state=dest,
                waiting_time=float(t[0]),
                elapsed=elapsed,
            )
        )
        idx = ctx.index([dest, ctx[idx][0], int(r.choice([-1, 1])), int(r.integers(2))])
        age = 0.0
    return dict(mode="joint", unit=UNIT, id=trial["id"], valid_physical_time=False, events=events)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("repeat", type=int)
    parser.add_argument("entry", nargs=4, type=int, help="state previous direction water")
    parser.add_argument("--age", type=float, required=True)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    path = ARCHIVE / "kernel.json"
    if sha(path) != json.loads((ARCHIVE / "manifest.json").read_text())[path.name]:
        raise ValueError("released kernel has changed")
    print(json.dumps(simulate(json.loads(path.read_text()), **vars(args)), indent=2))
