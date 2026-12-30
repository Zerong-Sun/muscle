"""Open just the long-reference samples after both sets of predictions are frozen."""

import argparse
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
from explore import (
    ATOMIC,
    BASE,
    CA,
    HERE,
    NAMES,
    changes,
    digest,
    group_key,
    read,
    require,
    save,
    validate,
    verify_inputs,
)


def open_gate(out):
    production = verify_inputs()
    prediction = BASE / "predictions/freeze.json"
    require(prediction.is_file(), "waiting for prediction lock")
    validate(HERE / "long.sha256")
    lock = json.loads((out / "freeze.json").read_text())
    require(lock["production"] == production, "wrong production")
    require(lock["protocol"] == digest(HERE / "protocol.sha256"), "wrong protocol")
    require(lock["explore"] == digest(HERE / "explore.py"), "different selection code")
    for name, sha in lock["files"].items():
        require(digest(out / name) == sha, "candidate files changed")
    return digest(prediction)


def window_sets(frames):
    require(len(frames) >= 4, "short reference")
    window = frames[3:] & frames[2:-1] & frames[1:-2] & frames[:-3]
    return window


def long_reference(out):
    prediction = open_gate(out)
    candidates = sorted({g["group"] for g in read(out / "groups.csv")})
    path = ATOMIC / "reference/sealed/results/2026-12-29/r01/samples.npz"
    with np.load(path, allow_pickle=False) as data:
        x = data["coords_nm"]
        atom_ids = data["atoms_zero_based"]
        step = data["step"]
    index = {int(v): k for k, v in enumerate(atom_ids)}
    require(len(index) == len(atom_ids) == x.shape[2], "unexpected atom mapping")
    xyz = x[:, :, [index[i] for i in CA]]
    if step.ndim == 2:
        require((step == step[0]).all(), "different saved steps")
        step = step[0]
    require(xyz.shape[1] == len(step) and step[0] == 0 and (np.diff(step) > 0).all(), "steps")
    require(np.isfinite(xyz).all(), "reference coordinates")
    xyz = xyz[:, 1:]
    step = step[1:]
    groups = Counter()
    overview = []
    matches = []
    for rep, trace in enumerate(xyz):
        frames = changes(trace)
        windows = window_sets(frames)
        window_count = windows.sum(1)
        seen = set()
        for row in windows[window_count >= 3]:
            seen.update(
                group_key(group) for group in itertools.combinations(np.flatnonzero(row), 3)
            )
        groups.update(seen)
        overview.append(
            dict(
                replica_index=rep,
                frames=len(trace),
                windows=len(windows),
                windows_ge3=int((window_count >= 3).sum()),
                peak=int(window_count.max()),
                groups=len(seen),
            )
        )
        for group in candidates:
            columns = [NAMES.index(label) for label in group.split("|")]
            ends = np.flatnonzero(windows[:, columns].all(1))
            matches.append(
                dict(
                    group=group,
                    replica_index=rep,
                    single=int(frames[:, columns].all(1).any()),
                    sustained=int(bool(len(ends))),
                    first_end_step=int(step[ends[0] + 3]) if len(ends) else "",
                )
            )
    destination = out / "reference"
    destination.mkdir()
    save(destination / "replicas.csv", overview)
    save(
        destination / "matches.csv",
        matches,
        "group replica_index single sustained first_end_step".split(),
    )
    save(
        destination / "support.csv",
        [
            dict(
                group=g,
                single_replicas=sum(r["single"] for r in matches if r["group"] == g),
                sustained_replicas=groups[g],
            )
            for g in candidates
        ],
        "group single_replicas sustained_replicas".split(),
    )
    save(
        destination / "frequency.csv",
        [
            dict(supporting_replicas=n, reference_groups=sum(v == n for v in groups.values()))
            for n in range(1, len(xyz) + 1)
        ],
    )
    meta = {
        "reference": digest(path),
        "query": digest(out / "freeze.json"),
        "predictions": prediction,
        "metric": digest(HERE / "holdout.py"),
        "supplement": digest(HERE / "long.sha256"),
        "replicas": len(xyz),
        "after_zero": len(step),
        "first_step": int(step[0]),
        "last_step": int(step[-1]),
        "spacing_steps": np.unique(np.diff(step)).tolist(),
        "candidates": len(candidates),
        "reference_groups": len(groups),
        "files": {p.name: digest(p) for p in sorted(destination.glob("*.csv"))},
    }
    (destination / "audit.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    long_reference(parser.parse_args().output)
