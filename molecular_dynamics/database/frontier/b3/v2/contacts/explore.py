"""Evaluate public-A contact changes without consulting the long reference."""

import argparse
import csv
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATOMIC = HERE.parent / "atomic"
START = ATOMIC / "reference/public/start.pdb"
BASE = ATOMIC / "results/2026-12-29"
PROD = BASE / "production"
RESULT = HERE / "results/2026-12-29/r01"
ARMS = ("restart", "direct", "frontier", "hybrid", "reap_like")
SEEDS = (6731, 6732, 6733, 6734)
TRIALS = [f"{a}_{s}" for a in ARMS for s in SEEDS]


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, rows, header=None):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=header or rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def validate(path):
    for line in path.read_text().splitlines():
        sha, name = line.split("  ", 1)
        require(digest(path.parent / name) == sha, f"file changed: {name}")


def public_geometry():
    atoms = [line for line in START.read_text().splitlines() if line.startswith("ATOM  ")]
    ca = np.array([i for i, line in enumerate(atoms) if line[12:16] == " CA "])
    require([int(atoms[i][22:26]) for i in ca] == list(range(1, 36)), "CA numbering")
    xyz = np.array([[float(atoms[i][j : j + 8]) / 10 for j in (30, 38, 46)] for i in ca])
    return ca, xyz


CA, A = public_geometry()
LEFT, RIGHT = np.triu_indices(29, 4) + np.array([[3], [3]])


def distances(x):
    return np.linalg.norm(x[..., LEFT, :] - x[..., RIGHT, :], axis=-1)


D0 = distances(A)
LOSE = D0 <= 0.77
GAIN = D0 >= 0.83
NAMES = [
    f"{i + 1:02}-{j + 1:02}" + ("-" if lose else "+" if g else "?")
    for i, j, lose, g in zip(LEFT, RIGHT, LOSE, GAIN, strict=True)
]


def changes(x):
    d = distances(x.astype(np.float64))
    return (LOSE & (d >= 0.83)) | (GAIN & (d <= 0.77))


def group_key(group):
    return "|".join(NAMES[i] for i in group)


def verify_inputs():
    validate(HERE / "protocol.sha256")
    freeze = json.loads((PROD / "freeze.json").read_text())
    require(freeze["input"] == digest(START), "start changed")
    require(freeze["code"] == digest(ATOMIC / "search_atomic.py"), "search changed")
    costs = read(PROD / "costs.csv")
    require(
        len(costs) == 60 and {r["trial"] for r in costs} == set(TRIALS), "incomplete production"
    )
    for trial in TRIALS:
        require(
            [int(r["steps"]) for r in costs if r["trial"] == trial] == [3000, 6000, 9000], trial
        )
        for filename in ("trace.npz", "segments.csv"):
            key = trial + "/" + filename
            require(digest(PROD / key) == freeze["files"][key], key)
    return digest(PROD / "freeze.json")


def load_trial(trial):
    seed = int(trial.rsplit("_", 1)[1])
    rows = read(PROD / trial / "segments.csv")
    with np.load(PROD / trial / "trace.npz", allow_pickle=False) as data:
        frames = data["frames"]
        initial = data["initial"]
    require(len(rows) == 18 and frames.shape == (18, 10, len(initial[0]), 3), trial)
    changed = changes(frames[:, :, CA])
    segments = []
    for sid, r in enumerate(rows):
        rnd, slot = divmod(sid, 6)
        require([int(r[k]) for k in ("segment", "round", "slot")] == [sid, rnd + 1, slot], trial)
        kind = r["kind"]
        parent, root, v = (int(r[k]) for k in ("parent", "root", "velocity_seed"))
        require(kind in (("explore",) if slot < 4 else ("pad", "verify")), trial)
        if parent >= 0:
            require(parent < sid and segments[parent]["kind"] == "explore", trial)
            require(root == segments[parent]["root"] and kind != "pad", trial)
            require(np.array_equal(initial[sid].astype("f4"), frames[parent, -1]), "parent frame")
            require((kind == "verify") == (parent // 6 == rnd), trial)
        else:
            require(parent == -1 and root == sid and kind != "verify", trial)
        require(
            v == (0 if parent >= 0 and kind == "explore" else seed * 100 + sid), "velocity seed"
        )
        if slot == 5:
            require(segments[-1]["kind"] == kind and segments[-1]["parent"] == parent, trial)
        valid = int(r["valid"]) == 1 and np.isfinite(frames[sid]).all()
        tail = changed[sid, -4:]
        stable = tuple(np.flatnonzero(tail.all(0))) if valid else ()
        segments.append(
            dict(
                trial=trial,
                segment=sid,
                round=rnd + 1,
                kind=kind,
                parent=parent,
                root=root,
                velocity_seed=v,
                valid=int(valid),
                last=int(tail[-1].sum()),
                tail_max=int(tail.sum(1).max()),
                stable=len(stable),
                contacts=group_key(stable),
            )
        )
    return segments


def adjudicate(trial, segments):
    """One triple, two exploration roots, both launches from one exact parent."""
    seen = defaultdict(list)
    children = defaultdict(list)
    for s in segments:
        if s["kind"] == "verify":
            children[s["parent"]].append(s)
        if s["kind"] == "explore" and s["valid"]:
            for group in itertools.combinations(s["contacts"].split("|"), 3):
                seen[group].append(s)
    rows = []
    for group, hits in sorted(seen.items()):
        earliest = {}
        tested = []
        both = []
        for s in hits:
            earliest.setdefault(s["root"], s["round"])
            pair = children[s["segment"]]
            if pair:
                require(
                    len(pair) == 2 and pair[0]["velocity_seed"] != pair[1]["velocity_seed"], trial
                )
                kept = sum(c["valid"] and set(group) <= set(c["contacts"].split("|")) for c in pair)
                tested.append(f"{s['segment']}/{kept}")
                if kept == 2:
                    both.append(s["round"])
        repeat = len(earliest) >= 2
        passed = repeat and bool(both)
        first = max(sorted(earliest.values())[1], min(both)) * 3000 if passed else ""
        rows.append(
            dict(
                trial=trial,
                group="|".join(group),
                segments="|".join(str(s["segment"]) for s in hits),
                roots="|".join(map(str, sorted(earliest))),
                n_roots=len(earliest),
                tested_parents_kept="|".join(tested),
                tested=int(bool(tested)),
                both=int(bool(both)),
                repeat=int(repeat),
                passed=int(passed),
                first_steps=first,
            )
        )
    return rows


def summary(trial, segments, groups):
    ex = [s for s in segments if s["kind"] == "explore" and s["valid"]]
    return dict(
        trial=trial,
        arm=trial.rsplit("_", 1)[0],
        steps=9000,
        valid=len(ex),
        verification_segments=sum(s["kind"] == "verify" for s in segments),
        roots=len({s["root"] for s in ex}),
        last_ge3=sum(s["last"] >= 3 for s in ex),
        stable1=sum(s["stable"] == 1 for s in ex),
        stable2=sum(s["stable"] == 2 for s in ex),
        stable_ge3=sum(s["stable"] >= 3 for s in ex),
        groups=len(groups),
        tested=sum(g["tested"] for g in groups),
        both=sum(g["both"] for g in groups),
        repeat=sum(g["repeat"] for g in groups),
        repeated_untested=sum(g["repeat"] and not g["tested"] for g in groups),
        repeated_failed=sum(g["repeat"] and g["tested"] and not g["both"] for g in groups),
        passed=sum(g["passed"] for g in groups),
        first_steps=min((g["first_steps"] for g in groups if g["passed"]), default=""),
    )


def explore(out):
    production = verify_inputs()
    out.mkdir(parents=True, exist_ok=False)
    all_segments, all_groups, trials = [], [], []
    for trial in TRIALS:
        segments = load_trial(trial)
        groups = adjudicate(trial, segments)
        trials.append(summary(trial, segments, groups))
        all_segments.extend(segments)
        all_groups.extend(groups)
    save(out / "segments.csv", all_segments)
    save(
        out / "groups.csv",
        all_groups,
        (
            "trial group segments roots n_roots tested_parents_kept "
            "tested both repeat passed first_steps"
        ).split(),
    )
    save(out / "trials.csv", trials)
    arms = []
    for arm in ARMS:
        data = [t for t in trials if t["arm"] == arm]
        totals = {
            k: sum(t[k] for t in data) for k in data[0] if k not in ("trial", "arm", "first_steps")
        }
        arms.append(dict(arm=arm, **totals, passed_trials=sum(t["passed"] > 0 for t in data)))
    save(out / "methods.csv", arms)
    save(
        out / "pairs.csv",
        [dict(pair=n, initial_nm=f"{d:.9f}") for n, d in zip(NAMES, D0, strict=True)],
    )
    paths = sorted(out.glob("*.csv"))
    meta = {
        "protocol": digest(HERE / "protocol.sha256"),
        "production": production,
        "explore": digest(HERE / "explore.py"),
        "files": {p.name: digest(p) for p in paths},
    }
    (out / "freeze.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("Frozen contact candidates", digest(out / "freeze.json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    explore(parser.parse_args().output)
