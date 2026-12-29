"""Read a v3 dual-reviewed release. No fitting, scoring, or access to latent parameters."""

import argparse
import json
import math

import numpy as np
from c3_shared import AGES, ARCHIVE, VERSION, read, sha
from design import UNIT, contexts
from process import draw


def reject(reason, source=None):
    return dict(
        mode="abstain",
        reason=reason,
        next_state=None,
        waiting_time=None,
        valid_physical_time=False,
        source=source,
    )


def integer(value):
    return type(value) is int


def number(value):
    return type(value) in (float, int) and -1e100 < value < 1e100 and math.isfinite(value)


def simulate(doc, group, repeat, entry, age, *, steps=1, seed=0, unit=UNIT):
    """Select a single replicate and condition its first event on survival to age."""
    if (
        not isinstance(doc, dict)
        or doc.get("schema") != VERSION
        or doc.get("unit") != UNIT
        or unit != UNIT
        or doc.get("valid_physical_time") is not False
    ):
        return reject("scope_or_unit")
    if not isinstance(group, str) or group not in doc["systems"]:
        return reject("unknown_group")
    selected = doc["systems"][group]
    if not integer(repeat) or not 0 <= repeat < len(selected["trials"]):
        return reject("unknown_repeat")
    record = selected["trials"][repeat]
    source = dict(id=record["id"], path=record["source"], sha256=record["sha256"])
    ctx = selected["contexts"]
    if (
        not isinstance(entry, (tuple, list))
        or not all(integer(i) for i in entry)
        or list(entry) not in ctx
    ):
        return reject("unknown_entry", source)
    idx = ctx.index(list(entry))
    source["entry_index"] = idx
    if not number(age) or age not in AGES or age not in doc["ages"]:
        return reject("unvalidated_age", source)
    if not integer(steps) or steps <= 0:
        return reject("invalid_steps", source)
    if not integer(seed) or seed < 0:
        return reject("invalid_seed", source)
    rng = np.random.default_rng(seed)
    mode = record["mode"]
    if mode == "exit_only":
        if age != 0 or steps != 1:
            return reject("one_exit_at_entry_only", source)
        probs = record["exit"][idx]
        return dict(
            mode=mode,
            source=source,
            valid_physical_time=False,
            probabilities=probs,
            next_state=int(rng.choice(len(probs), p=probs)),
            waiting_time=None,
            reason=record["failed"],
        )
    if mode != "joint" or record["failed"]:
        return reject(record["failed"] or "not_released", source)
    if age != 0 and [age, idx] not in record["residual"]:
        return reject("insufficient_support_or_residual_validation", source)
    rates, cuts = np.asarray(record["rates"]), np.asarray(record["cuts"])
    result = []
    elapsed = 0.0
    for _ in range(steps):
        wait, dest = draw(rng, rates, cuts, np.array([idx]), np.array([age]))
        j = int(dest[0])
        elapsed += float(wait[0])
        result.append(
            dict(
                entry=ctx[idx],
                age=age,
                next_state=j,
                waiting_time=float(wait[0]),
                elapsed=elapsed,
                estimated_cut=cuts[idx] or None,
            )
        )
        idx = ctx.index([j, ctx[idx][0], int(rng.choice([-1, 1])), int(rng.integers(2))])
        age = 0
    return dict(mode=mode, source=source, valid_physical_time=False, unit=UNIT, events=result)


def load_release(root=ARCHIVE):
    path = root / "kernel.json"
    manifest = read(root / "manifest.json")
    if sha(path) != manifest["kernel.json"]:
        raise ValueError("invalid release checksum")
    doc = read(path)
    for key, file in [
        ("freeze", "freeze.json"),
        ("calibration", "calibration.json"),
        ("review", "test.json"),
    ]:
        if sha(root / file) != doc[key] or manifest[file] != doc[key]:
            raise ValueError("missing or invalid review")
    for system in doc["systems"].values():
        n = max(x[0] for x in system["contexts"]) + 1
        if [list(x) for x in contexts(n)] != system["contexts"]:
            raise ValueError("invalid context order")
        for item in system["trials"]:
            if (
                item["source"] != f"train/{item['id']}.npz"
                or manifest[item["source"]] != item["sha256"]
            ):
                raise ValueError("missing provenance")
    return doc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group")
    parser.add_argument("repeat", type=int)
    parser.add_argument("entry", type=int, nargs=4, help="current previous direction water")
    parser.add_argument("--age", type=float)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--unit", default=UNIT)
    parser.add_argument("--panel", choices=("main", "dose"), default="main")
    args = parser.parse_args()
    root = ARCHIVE if vars(args).pop("panel") == "main" else ARCHIVE.parent / "dose-003"
    try:
        result = simulate(load_release(root), **vars(args))
        source = result.get("source")
        if source and sha(root / source["path"]) != source["sha256"]:
            result = reject("changed_observations")
        elif source:
            source["archive"] = root.name
    except (OSError, ValueError, KeyError, IndexError, TypeError):
        result = reject("invalid_archive")
    print(json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
