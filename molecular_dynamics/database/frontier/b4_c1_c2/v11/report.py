"""V11 assessment. Reference replicas 2, 3 and 4 are only read at evaluation."""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()
import argparse
import hashlib
import sys
from pathlib import Path
from unittest.mock import patch

import collective as model
import numpy as np

v = model.v
RESULT = model.HERE / "analysis"
with patch.dict(sys.modules, trial=v):
    ev = model.local("evaluate")
with patch.dict(sys.modules, trial=model.local("trial")):
    old = model.local("evaluate")


def features(x, pairs):
    i, j = pairs.T
    return (np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1) < 0.8).astype(float)


def learn_axis(refs, pairs):
    state = model.states(refs)
    f = features(refs, pairs)
    anchors = []
    for role in (-1, 1):
        means = np.stack([r[s == role].mean(0) for s, r in zip(state, f, strict=True)])
        assert np.isfinite(means).all()
        anchors.append(means.mean(0))
    closed, opened = anchors
    delta = opened - closed
    assert delta @ delta > 0
    return closed, delta / (delta @ delta)


def score(x, pairs, axis):
    return (features(x, pairs) - axis[0]) @ axis[1]


def gate(local, score):
    return bool(local and (score[:, -3:] >= 0.5).all())


def contrast(paths, slots, pairs, axis):
    status = model.states(paths)
    pr = score(paths, pairs, axis)
    active = status == 1
    n = int(active.sum())
    if slots is not None:
        assert len(slots) * 2 == len(paths)
        for j, s in enumerate(slots):
            section = pr[2 * j : 2 * j + 2]
            s[f"minimum_{len(pairs)}"] = float(section[:, -3:].min())
            s[f"pass_{len(pairs)}"] = gate(s["final3"], section)
    return dict(
        n_pairs=len(pairs),
        opened_frames=n,
        open_score=float(pr[active].mean()) if n else None,
        open_above=int((pr[active] >= 0.5).sum()),
        open_initial=int(active[:, 0].sum()),
        open_final=int(active[:, -1].sum()),
        mean_final=float(pr[:, -1].mean()),
        mean_after_start=float(pr[:, 1:].mean()),
        qualified=sum(s[f"pass_{len(pairs)}"] for s in slots) if slots is not None else None,
        per_time_open=(active).sum(0).tolist(),
        per_time_combined=(active & (pr >= 0.5)).sum(0).tolist(),
    )


def verify_trial(folder, refs):
    wall = v.read(folder / "wall.json")
    frozen = v.read(folder / "freeze.json")
    assert frozen["source"] == model.checks() and frozen["seed"] == model.ROOT
    assert wall["freeze"] == v.digest(folder / "freeze.json")
    assert wall["development"] == v.digest(folder / "development.json")
    prep = v.read(folder / "development.json")
    assert v.digest(folder / "edges.json") == prep["edges"]
    assert (
        prep["replicas"] == [0, 1]
        and prep["dev_sha"] == hashlib.sha256(refs[:2].tobytes()).hexdigest()
    )
    edges = v.read(folder / "edges.json")
    for oldrow, newrow in zip(edges, model.fit(refs[:2]), strict=True):
        for k, val in newrow.items():
            np.testing.assert_allclose(oldrow[k], val, atol=1e-12, rtol=1e-10)
    assert [(r["block"], r["arm"]) for r in wall["ledger"]] == v.ORDER
    return wall, edges


def costs(wall, slots, common, times):
    # Training belongs to the generator. It was already in controller elapsed.
    shared_wall = dict(wall, elapsed_s=wall["elapsed_s"] - wall["training_s"])
    charge = dict(times, generate=times["generate"] + wall["training_s"])
    costs = ev.accounting(shared_wall, slots, common, charge)
    for arm, row in costs.items():
        del row["individual_analysis_s"]
        row["analysis_s"] = times[arm]
        row["dev_training_s"] = wall["training_s"] if arm == "generate" else 0.0
        row["combined_in_cap"] = sum(
            s["pass_1185"] for s in slots if s["arm"] == arm and s["block"] < row["blocks_in_cap"]
        )
    return costs


def run(folder, dest=None):
    if not __debug__:
        raise ValueError("assertions required")
    refs = np.load(model.REF)["refs"]
    wall, edges = verify_trial(folder, refs)
    held = refs[2:]
    assert held.shape == (3, 400, 56, 3)
    x = np.load(v.A)
    ca = x["ca"]
    base = x["x0"]
    ref = base[ca]
    full = model.contacts()
    guided = {(e["i"], e["j"]) for e in edges}
    subset = np.array([p for p in full if tuple(p) not in guided])
    assert (len(full), len(subset)) == (1185, 1155)
    axes = {
        name: (pairs, learn_axis(held, pairs))
        for name, pairs in [("overall", full), ("excluded", subset)]
    }
    rows, episodes, external, occup = ev.measure(held, ref, "reference", 1000.0)
    for line in rows + episodes:
        line["path"] = "reference-" + str(int(line["path"].split("-")[-1]) + 2)
    prior = old.verify_records(old.t.OUT)
    oldp, thermal, oldslots, _ = old.load_arm(old.t.OUT, prior, "generate", ca, base)
    oldobs = old.summarize(oldp, ref, "generate", thermal, oldslots, occup)[2]
    for name, (pairs, axis) in axes.items():
        oldobs[name] = contrast(oldp, oldslots, pairs, axis)
    summary = dict(reference=external, v8=oldobs)
    t_single = {}
    clocks = []
    slots = []
    for arm in ev.ARMS:
        tick = perf_counter()
        paths, thermal, tests, timing = ev.load_arm(folder, wall, arm, ca, base)
        for s in tests:
            s["scale"] = s.pop("target_nm")
        r, spans, obs = ev.summarize(paths, ref, arm, thermal, tests, occup)
        for name, (pairs, axis) in axes.items():
            obs[name] = contrast(paths, tests, pairs, axis)
        slots.extend(tests)
        clocks.extend(timing)
        rows.extend(r)
        episodes.extend(spans)
        summary[arm] = obs
        t_single[arm] = perf_counter() - tick
    data = dict(slots=slots, clocks=clocks, segments=rows, residences=episodes)
    assert len({i["system"] for i in clocks}) == 1
    if dest:
        dest.mkdir(exist_ok=False, parents=True)
        for name, items in data.items():
            ev.table(dest / (name + ".csv"), items)
        v.save(dest / "summary.json", summary)
        fee = costs(wall, slots, perf_counter() - START - sum(t_single.values()), t_single)
        v.save(dest / "costs.json", fee)
        v.save(
            dest / "manifest.json",
            dict(
                wall=v.digest(folder / "wall.json"),
                reference=v.digest(model.REF),
                score=v.digest(Path(__file__)),
                metrics=v.digest(model.V8 / "evaluate.py"),
                v8=v.digest(old.t.OUT / "wall.json"),
                files={p.name: v.digest(p) for p in sorted(dest.iterdir())},
            ),
        )
        print(fee)
    return summary, data


def compare(expected, observed):
    if isinstance(expected, dict):
        assert observed.keys() == expected.keys()
        for k, val in expected.items():
            compare(val, observed[k])
    elif isinstance(expected, (float, np.floating)):
        np.testing.assert_allclose(expected, float(observed), atol=1e-10, rtol=1e-9)
    else:
        assert str(expected) == str(observed)


def check(folder=model.OUT, dest=RESULT):
    log = v.read(dest / "manifest.json")
    assert log["score"] == v.digest(Path(__file__))
    assert log["metrics"] == v.digest(model.V8 / "evaluate.py")
    assert log["wall"] == v.digest(folder / "wall.json")
    assert log["v8"] == v.digest(old.t.OUT / "wall.json")
    assert log["reference"] == v.digest(model.REF)
    for k, d in log["files"].items():
        assert v.digest(dest / k) == d
    summary, data = run(folder)
    compare(summary, v.read(dest / "summary.json"))
    for label, items in data.items():
        for x, y in zip(items, ev.read_rows(dest / (label + ".csv")), strict=True):
            compare(x, y)
    charges = v.read(dest / "costs.json")
    assert (
        costs(
            v.read(folder / "wall.json"),
            data["slots"],
            charges["direct"]["shared_analysis_s"],
            {arm: charges[arm]["analysis_s"] for arm in ev.ARMS},
        )
        == charges
    )
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--src", type=Path, default=model.OUT)
    cli.add_argument("--dest", type=Path, default=RESULT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    results = check(args.src, args.dest) if args.check else run(args.src, args.dest)[0]
    print({arm: r["overall"] for arm, r in results.items() if arm != "reference"})
