"""Rebuild A-only selections, verify trajectories and then compare the fixed groups."""

import json
import sys
import tempfile
from pathlib import Path

import numpy as np
from replay import (
    ATOMIC,
    BASE,
    CA,
    HERE,
    OUT,
    RET,
    changes,
    digest,
    freeze,
    inputs,
    read,
    require,
    save,
    window_sets,
)
from explore import NAMES, LOSE, distances


def geometry(x):
    # Audit all saved search frames, not just nominated windows.
    b = np.linalg.norm(np.diff(x, axis=1), axis=-1)
    i, j = np.triu_indices(35, 2)
    require(b.min() >= 0.27 and b.max() <= 0.46, "CA continuity")
    require(np.linalg.norm(x[:, i] - x[:, j], axis=-1).min() > 0.25, "CA overlap")
    require(((distances(x)[:, LOSE] <= 0.95).mean(1) >= 0.70).all(), "CA retention")
    require(
        (np.linalg.norm(np.diff(x[:, 3:-3], axis=0), axis=-1).max(1) > 1e-6).all(), "frozen frame"
    )


def columns(r):
    return [NAMES.index(g) for g in r["group"].split("|")]


def score(out, dest):
    sel = out / "selection"
    shots = out / "shots"
    with tempfile.TemporaryDirectory(dir=HERE) as td:
        tmp = Path(td) / "recompute"
        freeze(tmp)
        for p in tmp.iterdir():
            require(digest(p) == digest(sel / p.name), "not frozen")
    rows = inputs()
    for r in rows:
        with np.load(RET / r["filename"]) as z:
            geometry(z["frames"][:, CA].astype(float))
    centers = read(sel / "centers.csv")
    lock = json.loads((shots / "freeze.json").read_text())
    require(
        lock["selection"] == digest(sel / "freeze.json")
        and lock["costs"] == digest(shots / "costs.csv"),
        "shot lock",
    )
    costs = read(shots / "costs.csv")
    require(
        [(r["rank"], int(r["shot"])) for r in costs]
        == [(c["rank"], j) for c in centers for j in (1, 2)],
        "shot count",
    )
    seeds = [r[k] for r in rows + costs for k in ("stream", "velocity")]
    require(len(set(seeds)) == len(seeds), "reused seed")
    details = []
    for r in costs:
        c = centers[int(r["rank"]) - 1]
        path = shots / r["filename"]
        require(digest(path) == r["sha256"], "changed shot")
        with np.load(RET / f"return_{c['replica']}.npz") as z:
            x = z["frames"][int(c["frame"]) - 1]
        with np.load(path) as z:
            f = z["frames"]
            require(np.array_equal(x, z["initial"]), "different center")
            require(
                f.shape == (50, 582, 3) and np.isfinite(f).all() and np.isfinite(z["energy"]).all(),
                "invalid shot",
            )
        mask = changes(f[:, CA])[:, columns(c)]
        stable = mask[-4:].all(0)
        details.append(
            dict(
                rank=c["rank"],
                shot=r["shot"],
                valid=r["valid"],
                tail_pairs=int(stable.sum()),
                matched=int(r["valid"] == "True" and stable.all()),
                sliding_windows=int(window_sets(mask).all(1).sum()),
            )
        )
    old = json.loads((HERE.parent / "results/2026-12-29/r01/reference/audit.json").read_text())
    ref = ATOMIC / "reference/sealed/results/2026-12-29/r01/samples.npz"
    require(
        old["predictions"] == digest(BASE / "predictions/freeze.json")
        and old["reference"] == digest(ref),
        "reference changed",
    )
    with np.load(ref) as z:
        ids = {int(a): k for k, a in enumerate(z["atoms_zero_based"])}
        xyz = z["coords_nm"][:, :, [ids[i] for i in CA]]
        steps = z["step"]
        require(
            xyz.shape == (4, 501, 35, 3) and (steps == np.arange(501) * 100).all(),
            "reference shape or steps",
        )
    long = []
    for i, x in enumerate(xyz[:, 1:]):
        w = window_sets(changes(x))
        for c in centers:
            match = np.flatnonzero(w[:, columns(c)].all(1))
            long.append(
                dict(
                    rank=c["rank"],
                    reference_index=i,
                    windows=len(match),
                    first_step=100 * (match[0] + 4) if len(match) else "",
                )
            )
    final = []
    for c in centers:
        n = sum(s["matched"] for s in details if s["rank"] == c["rank"])
        support = sum(lr["windows"] > 0 for lr in long if lr["rank"] == c["rank"])
        final.append(dict(**c, shots=n, both=int(n == 2), reference=support))
    dest.mkdir()
    for name, data in [("shots", details), ("reference", long), ("summary", final)]:
        save(dest / f"{name}.csv", data)
    info = dict(
        code=digest(Path(__file__)),
        selection=lock["selection"],
        trajectories=digest(shots / "freeze.json"),
        reference=old["reference"],
        input_steps=sum(int(r["steps"]) for r in rows),
        input_cpu_s=sum(float(r["cpu_s"]) for r in rows),
        shot_steps=sum(int(r["steps"]) for r in costs),
        shot_cpu_s=sum(float(r["cpu_s"]) for r in costs),
        elapsed_s=lock["elapsed"],
        files={p.name: digest(p) for p in sorted(dest.glob("*.csv"))},
    )
    (dest / "audit.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT
    if (out / "audit").exists():
        with tempfile.TemporaryDirectory(dir=HERE) as td:
            dest = Path(td) / "audit"
            score(out, dest)
            for p in dest.iterdir():
                require(digest(p) == digest(out / "audit" / p.name), p.name)
        print("Verified")
    else:
        score(out, out / "audit")
