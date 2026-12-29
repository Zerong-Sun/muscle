"""Draw a synthetic event path from a released, gated C3 kernel."""

import argparse
import json

import numpy as np
from kernel import draw
from protocol import CUT, UNIT, VERSION
from storage import ARCHIVE, sha


def simulate(doc, case, entry, age, *, model=None, steps=1, seed=0, unit=UNIT):
    """At nonzero age draw conditional residual times, never reset the clock."""

    def reject(reason):
        return dict(mode="abstain", reason=reason, next_state=None, waiting_time=None)

    if (
        doc.get("schema") != VERSION
        or doc.get("unit") != unit
        or unit != UNIT
        or doc.get("cut") != CUT
        or doc.get("valid_physical_time") is not False
    ):
        return reject("invalid_scope_or_unit")
    if case not in doc["systems"]:
        return reject("unknown_system")
    if age is None or not np.isfinite(age) or age < 0 or age > 10:
        return reject("age_unknown_or_outside_observation")
    if not isinstance(steps, int) or steps < 1:
        return reject("invalid_event_count")
    spec = doc["systems"][case]
    if entry is None or list(entry) not in spec["contexts"]:
        return reject("unsupported_entry")
    name = model if model is not None else spec["default"]
    if name not in spec["models"]:
        return reject("no_certified_model")
    arm = spec["models"][name]
    r = np.random.default_rng(seed)
    rep = int(r.integers(doc["repeats"]))
    index = spec["contexts"].index(list(entry))
    if arm["mode"] == "exit_only":
        if age != 0:
            return reject("residual_exit_not_validated")
        p = np.array(arm["exit"][rep][index])
        return dict(
            mode="exit_only",
            model=name,
            next_state=int(r.choice(len(p), p=p)),
            waiting_time=None,
            reason=arm["failed"],
        )
    if arm["mode"] != "joint" or arm["failed"]:
        return reject(arm["failed"])
    rates = np.array(arm["rates"][rep])
    events = []
    elapsed = 0.0
    for _ in range(steps):
        t, j = draw(r, rates, np.array([index]), np.array([age]))
        elapsed += float(t[0])
        current = spec["contexts"][index]
        events.append(
            dict(
                entry=current,
                age=age,
                next_state=int(j[0]),
                waiting_time=float(t[0]),
                elapsed=elapsed,
            )
        )
        new = [int(j[0]), current[0], int(r.choice([-1, 1])), int(r.integers(2))]
        index = spec["contexts"].index(new)
        age = 0.0
    return dict(
        mode="joint", model=name, repeat=rep, unit=unit, valid_physical_time=False, events=events
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("entry", nargs=4, type=int, help="state previous direction water")
    parser.add_argument("--age", required=True, type=float)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--model")
    args = parser.parse_args()
    path = ARCHIVE / "kernel.json"
    if sha(path) != json.loads((ARCHIVE / "manifest.json").read_text())[path.name]:
        raise ValueError("changed release")
    print(json.dumps(simulate(json.loads(path.read_text()), **vars(args)), indent=2))
