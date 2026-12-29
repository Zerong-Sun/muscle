"""Read-only release checks. Optional fresh replay in a temporary directory."""

import argparse
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
from c3_run import inspect, run
from c3_shared import (
    AGES,
    ARCHIVE,
    CONDITIONAL,
    HERE,
    MIN_OBS,
    THRESHOLDS,
    read,
    rows,
    sha,
    verify_files,
)
from c3_world import WORLDS
from design import REPS, TEST, contexts
from simulator import load_release, simulate


def require(condition, message):
    if not condition:
        raise ValueError(message)


def expected_groups():
    groups = {"double/full", "outside/full"}
    for world in WORLDS[2:]:
        inputs = ["n96", "n384", "n1536"]
        if world.endswith("strong"):
            inputs += ["n2", "frame0.05", "frame0.5", "shuffle"]
        groups.update(f"{world}/{x}" for x in inputs)
    return groups


def verify_stage(out, stage):
    verify_files(out, read(out / (stage + ".json")))
    directory = out / stage
    gates = read(directory / "gate.json")
    require(gates.keys() == expected_groups(), "wrong groups")
    launches = list((directory / "launches").glob("*.npz"))
    require(len(launches) == REPS * len(WORLDS), "missing launch data")
    for world in WORLDS:
        count = len(contexts(2 if world in WORLDS[:2] else 3)) * TEST
        for i in range(REPS):
            file = directory / "launches" / f"{world}_{i:02}.npz"
            with np.load(file) as sample:
                require(sample["snapshots"].shape == (count, 5), "lag sample count")
                require(np.isfinite(sample["hit"]).all(), "unresolved hit")
                for age in AGES:
                    t = sample[f"t{age}" if age else "wait"]
                    dest = sample[f"j{age}" if age else "dest"]
                    require(
                        t.shape == dest.shape == (count,)
                        and np.all(t > 0)
                        and np.isfinite(t).all(),
                        "invalid reference observations",
                    )
    trials = rows(directory / "trials.csv")
    summary = rows(directory / "scores.csv")
    require(len(trials) == 22 * REPS, "trial count")
    require(len({(x["group"], x["repeat"]) for x in trials}) == len(trials), "duplicate trial")
    failures = {}
    for s in summary:
        name = s["metric"]
        require(float(s["limit"]) == THRESHOLDS[name], "changed threshold")
        passed = float(s["upper95"]) <= THRESHOLDS[name]
        require(passed == (s["passed"] == "True"), "score versus gate")
        if not passed:
            failures.setdefault(s["group"], set()).add(name)
    eligible = {}
    support = Counter()
    for a in rows(directory / "conditional.csv"):
        key = (a["group"], int(a["repeat"]))
        support[key] += 1
        failed = {m for m, v in CONDITIONAL.items() if float(a[m]) > v}
        if int(a["support"]) < MIN_OBS:
            failed.add("support")
        require(set(a["fail"].split("|")) - {""} == failed, "conditional decision")
        if not failed:
            eligible.setdefault(key, []).append([int(a["age"]), int(a["entry"])])
    for r in trials:
        g, i = r["group"], int(r["repeat"])
        gate = gates[g][i]
        checks = [s for s in summary if s["group"] == g]
        require(gate["id"] == r["id"] and gate["repeat"] == i, "mismatched trial")
        if not checks:
            require(
                gate["mode"] == "abstain"
                and any(x["group"] == g and x["ok"] == "False" for x in trials),
                "missing metrics",
            )
            continue
        expected = set(THRESHOLDS)
        if g.startswith(("double/", "outside/")):
            expected.remove("corr")
        if not any(x["group"] == g and x["ck_tv"] for x in trials):
            expected.remove("ck_tv")
        require({s["metric"] for s in checks} == expected, "incomplete metrics")
        individual = {m for m, d in THRESHOLDS.items() if r[m] and float(r[m]) > d}
        require(
            set(gate["trial_failed"]) == individual
            and set(gate["group_failed"]) == failures.get(g, set()),
            "missing denial",
        )
        failed = individual.union(gate["group_failed"])
        mode = (
            "abstain" if {"history_gap", "exit_tv"} & failed else "exit_only" if failed else "joint"
        )
        require(mode == gate["mode"], "wrong mode")
        size = 8 if g.startswith(("double/", "outside/")) else 24
        require(support[g, i] == size * 3, "missing residual check")
        allowed = eligible.get((g, i), []) if mode == "joint" else []
        require(gate["residual"] == allowed, "residual access")
    return gates


def verify(out):
    files = read(out / "manifest.json")
    require(
        set(files)
        == {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()} - {"manifest.json"},
        "archive file list",
    )
    verify_files(out, files)
    tasks, mapping = inspect(out)
    require(len(tasks) == 504 and not read(out / "design.json")["dev"], "not a formal panel")
    for f in ("costs.csv", "fit_costs.csv"):
        require(all(r["status"] == "ok" for r in rows(out / f)), "recorded failure")
    doc = load_release(out)
    pre, test = [verify_stage(out, s) for s in ("calibration", "test")]
    require(doc["systems"].keys() == expected_groups(), "release incomplete")
    require(
        not {v for k, v in files.items() if k.startswith("calibration/launches/")}
        & {v for k, v in files.items() if k.startswith("test/launches/")},
        "reused holdout",
    )
    counts = Counter()
    for group, system in doc["systems"].items():
        require(len(system["trials"]) == REPS, "missing release trials")
        for i, trial in enumerate(system["trials"]):
            a, b = pre[group][i], test[group][i]
            key = trial["id"]
            world, variant = group.split("/")
            target = "double" if world == "outside" else world
            m = mapping[key]
            require(
                (m["world"], m["repeat"], m["variant"]) == (target, i, variant), "misrouted fit"
            )
            require(a["id"] == b["id"] == key, "wrong source")
            allowed = [p for p in a["residual"] if p in b["residual"]]
            require(trial["residual"] == allowed, "conditional permission expanded")
            modes = {a["mode"], b["mode"]}
            mode = (
                "abstain"
                if "abstain" in modes
                else "exit_only"
                if "exit_only" in modes
                else "joint"
            )
            counts[mode] += 1
            require(trial["mode"] == mode, "release permission expanded")
            fields = {"abstain": set(), "exit_only": {"exit"}, "joint": {"rates", "cuts"}}[mode]
            require(fields == set(trial) & {"exit", "rates", "cuts"}, "leak in reduced mode")
            with np.load(out / "forecasts" / f"{key}.npz") as f:
                for name in fields:
                    np.testing.assert_array_equal(f[name], trial[name])
                if f["ok"]:
                    np.testing.assert_allclose(f["exit"].sum(1), 1)
                    np.testing.assert_allclose(f["cif"].sum(2) + f["survival"], 1)
                for age, idx in allowed:
                    require(f["support"][AGES.index(age), idx] >= MIN_OBS, "unobserved age")
            ctx = system["contexts"]
            reply = simulate(doc, group, i, ctx[0], 0)
            require(reply["mode"] == mode and not reply["valid_physical_time"], "wrong response")
            if mode != "joint":
                require(reply["waiting_time"] is None, "clock leaked")
            if allowed:
                age, idx = allowed[0]
                require(
                    simulate(doc, group, i, ctx[idx], age)["mode"] == "joint", "lost continuation"
                )
    print(len(files), "files,", len(tasks), "packets,", dict(counts), flush=True)


def compare(old, new, exclude):
    files = {p.relative_to(old) for p in old.rglob("*") if p.is_file()}
    require(
        files == {p.relative_to(new) for p in new.rglob("*") if p.is_file()}, "different outputs"
    )
    for p in files:
        if p.name not in exclude:
            require(sha(old / p) == sha(new / p), str(p))


def replay():
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        for name, script in [
            ("dev-003", "c3_dev.py"),
            ("flux-003", "c3_flux.py"),
            ("handoff-003", "c3_handoff.py"),
        ]:
            subprocess.run([sys.executable, "-B", HERE / script, base / name], check=True)
            compare(ARCHIVE.parent / name, base / name, {"manifest.json", "costs.csv"})
        new = base / "formal"
        run(new)
        compare(ARCHIVE, new, {"manifest.json", "environment.json", "costs.csv", "fit_costs.csv"})
        print("Replay matched raw arrays, frozen forecasts, both reviews and kernel.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    verify(ARCHIVE)
    if args.replay:
        replay()
