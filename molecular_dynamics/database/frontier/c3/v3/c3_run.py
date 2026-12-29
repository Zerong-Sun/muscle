"""Run v3 as training -> blind forecast freeze -> calibration freeze -> final review."""

import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from c3_score import decide, measure, paired_scores
from c3_shared import (
    AGES,
    HERE,
    THRESHOLDS,
    VERSION,
    checksum,
    read,
    save_json,
    sha,
    table,
    timer,
    verify_files,
)
from c3_world import SEED, WORLDS, law, validation, variants
from design import REPS, TEST, UNIT, contexts

PUBLIC = (
    "c3_shared.py",
    "c3_fit.py",
    "../v1/storage.py",
    "../v2/estimate.py",
    "../v2/process.py",
    "../v2/blind.py",
    "../v2/design.py",
    "../v2/archive.py",
)
CODE = (
    *PUBLIC,
    "../v1/benchmark.py",
    "../v2/measure.py",
    "../v2/reference.py",
    "c3_world.py",
    "c3_run.py",
    "c3_score.py",
    "c3_dev.py",
    "PROTOCOL.md",
)


def sources():
    return {name: sha(HERE / name) for name in CODE}


def prepare(out, dev):
    path = out / "train"
    path.mkdir()
    tasks, private, stats = {}, {}, []
    reps = 2 if dev else REPS
    seed = np.random.default_rng([SEED, 123, int(dev)])
    names = iter(seed.permutation(21 * reps))
    for rep in range(reps):
        for world in WORLDS:
            if world == "outside":
                continue
            with timer(out, "training", world, rep):
                packets = variants(world, rep, dev)
                ctx, _, cut = law(world, rep, dev)
                if world == "double":
                    twin = variants("outside", rep, dev)["full"]
                    for k, x in twin.items():
                        np.testing.assert_array_equal(x, packets["full"][k])
                # Identical propagation random stream within a family and replicate.
                n = 2 if world == "double" else 3
                seed_id = 0 if n == 2 else 1 if world.startswith("triple") else 2
                forecast_seed = int(
                    np.random.default_rng([SEED, 128, seed_id, rep, int(dev)]).integers(2**60)
                )
                for variant, packet in packets.items():
                    key = f"u{next(names):04d}"
                    file = path / f"{key}.npz"
                    np.savez_compressed(file, **packet)
                    tasks[key] = dict(sha256=sha(file), n=n, seed=forecast_seed)
                    private[key] = dict(world=world, variant=variant, repeat=rep, cuts=cut.tolist())
                    mask = packet["known"]
                    j = packet["dest"]
                    rec = dict(
                        id=key,
                        world=world,
                        variant=variant,
                        repeat=rep,
                        known=int(mask.sum()),
                        unknown=int((~mask).sum()),
                        right=int((mask & (j < 0)).sum()),
                        min_exit=int(((j >= 0) & mask).sum(1).min()),
                        changed=None,
                    )
                    if variant.startswith(("frame", "shuffle")):
                        rec["changed"] = int(((j != packets["n1536"]["dest"]) & mask).sum())
                    stats.append(rec)
    if len(tasks) != 21 * reps:
        raise ValueError("unexpected packet count")
    save_json(out / "tasks.json", dict(sorted(tasks.items())))
    save_json(out / "mapping.json", private)
    table(out / "exposure.csv", stats)


def blind(out):
    with tempfile.TemporaryDirectory() as temp:
        with timer(out, "copy_public"):
            work = Path(temp) / "v3"
            work.mkdir()
            for f in PUBLIC:
                (work / f).parent.mkdir(exist_ok=True)
                shutil.copyfile(HERE / f, work / f)
            shutil.copytree(out / "train", work / "train")
            shutil.copyfile(out / "tasks.json", work / "tasks.json")
        try:
            subprocess.run(
                [sys.executable, "-B", "-s", "-E", "c3_fit.py", "."], cwd=work, check=True
            )
        finally:
            if (work / "costs.csv").exists():
                shutil.copyfile(work / "costs.csv", out / "fit_costs.csv")
        shutil.copytree(work / "forecasts", out / "forecasts")
        shutil.copyfile(work / "predictions.json", out / "predictions.json")
    save_json(
        out / "freeze.json",
        checksum(
            out,
            [
                out / n
                for n in (
                    "tasks.json",
                    "mapping.json",
                    "predictions.json",
                    "design.json",
                    "exposure.csv",
                )
            ],
        ),
    )


def inspect(out):
    verify_files(out, read(out / "freeze.json"))
    if sources() != read(out / "design.json")["code"]:
        raise ValueError("changed protocol or code")
    tasks = read(out / "tasks.json")
    mapping = read(out / "mapping.json")
    predictions = read(out / "predictions.json")
    if tasks.keys() != mapping.keys() or set(predictions) != {
        f"forecasts/{key}.npz" for key in tasks
    }:
        raise ValueError("missing packet")
    verify_files(out, predictions)
    verify_files(out, {f"train/{key}.npz": v["sha256"] for key, v in tasks.items()})
    return tasks, mapping


def review(out, stage, dev):
    dest = out / stage
    dest.mkdir()
    (dest / "launches").mkdir()
    tasks, mapping = inspect(out)
    if stage == "test":
        verify_files(out, read(out / "calibration.json"))
    trials, ages, curves = [], [], []
    for world in WORLDS:
        for rep in range(2 if dev else REPS):
            file = dest / "launches" / f"{world}_{rep:02d}.npz"
            with timer(out, stage + "_draw", world, rep):
                np.savez_compressed(file, **validation(world, rep, stage, dev))
            with timer(out, stage + "_read", world, rep):
                with np.load(file) as z:
                    obs = dict(z)
            for key, row in mapping.items():
                source = "double" if world == "outside" else world
                if row["repeat"] != rep or row["world"] != source:
                    continue
                group = world + "/" + row["variant"]
                with timer(out, stage + "_score", group, rep):
                    with np.load(out / "forecasts" / f"{key}.npz") as p:
                        y = dict(p)
                    r, by_age, points = measure(key, group, rep, contexts(tasks[key]["n"]), y, obs)
                    trials.append(r)
                    ages.extend(by_age)
                    curves.extend(points)
    with timer(out, stage + "_summary"):
        if len(trials) != 22 * (2 if dev else REPS):
            raise ValueError("incomplete panel")
        table(dest / "trials.csv", trials)
        table(dest / "conditional.csv", ages)
        table(dest / "survival.csv", curves)
        if not dev:
            scores = paired_scores(trials, SEED + 55)
            table(dest / "scores.csv", scores)
            save_json(dest / "gate.json", decide(trials, ages, scores))
    save_json(
        out / (stage + ".json"),
        checksum(out, [out / "freeze.json", *[p for p in dest.rglob("*") if p.is_file()]]),
    )


def release(out):
    verify_files(out, read(out / "calibration.json"))
    verify_files(out, read(out / "test.json"))
    tasks, _ = inspect(out)
    pre, test = [read(out / s / "gate.json") for s in ("calibration", "test")]
    kernel = dict(
        schema=VERSION,
        unit=UNIT,
        valid_physical_time=False,
        ages=AGES,
        freeze=sha(out / "freeze.json"),
        calibration=sha(out / "calibration.json"),
        review=sha(out / "test.json"),
        systems={},
    )
    modes = ["abstain", "exit_only", "joint"]
    report = []
    ledger = []
    for group, planned in pre.items():
        n = tasks[planned[0]["id"]]["n"]
        ctx = contexts(n)
        trials = []
        for a, b in zip(planned, test[group], strict=True):
            key = a["id"]
            if key != b["id"] or a["repeat"] != b["repeat"]:
                raise ValueError("inconsistent replicate")
            mode = min((a["mode"], b["mode"]), key=modes.index)
            reason = sorted(
                set(a["group_failed"] + b["group_failed"] + a["trial_failed"] + b["trial_failed"])
            )
            allowed = [pair for pair in a["residual"] if pair in b["residual"]]
            unit = dict(
                id=key,
                mode=mode,
                failed=reason,
                residual=allowed,
                source=f"train/{key}.npz",
                sha256=tasks[key]["sha256"],
            )
            with np.load(out / "forecasts" / f"{key}.npz") as p:
                for attr in {"joint": ("cuts", "rates"), "exit_only": ("exit",), "abstain": ()}[
                    mode
                ]:
                    unit[attr] = p[attr].tolist()
            trials.append(unit)
            ledger.append(
                dict(
                    group=group,
                    repeat=a["repeat"],
                    id=key,
                    before=a["mode"],
                    independent=b["mode"],
                    released=mode,
                    offered_residual=len(a["residual"]),
                    released_residual=len(allowed),
                    reasons="|".join(reason),
                )
            )
        kernel["systems"][group] = dict(contexts=ctx, trials=trials)
        entries = [r for r in ledger if r["group"] == group]

        def count(col, mode, records):
            return sum(r[col] == mode for r in records)

        report.append(
            dict(
                group=group,
                planned_joint=count("before", "joint", entries),
                planned_exit=count("before", "exit_only", entries),
                joint=count("released", "joint", entries),
                exit_only=count("released", "exit_only", entries),
                abstain=count("released", "abstain", entries),
                offered_residual=sum(r["offered_residual"] for r in entries),
                released_residual=sum(r["released_residual"] for r in entries),
                total_residual=len(ctx) * REPS * (len(AGES) - 1),
            )
        )
    save_json(out / "kernel.json", kernel)
    table(out / "decisions.csv", report)
    table(out / "release.csv", ledger)


def run(out, dev=False):
    start = time.perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    save_json(
        out / "environment.json",
        dict(
            python=platform.python_version(),
            system=platform.platform(),
            numpy=np.__version__,
            base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=HERE, text=True).strip(),
        ),
    )
    save_json(
        out / "design.json",
        dict(
            code=sources(),
            seed=SEED,
            dev=dev,
            reps=2 if dev else REPS,
            test=TEST,
            ages=AGES,
            thresholds=THRESHOLDS,
            unit=UNIT,
        ),
    )
    prepare(out, dev)
    blind(out)
    print("frozen", sha(out / "freeze.json"), flush=True)
    for stage in ("calibration", "test"):
        review(out, stage, dev)
        print(stage, sha(out / (stage + ".json")), flush=True)
    if not dev:
        with timer(out, "release"):
            release(out)
    save_json(out / "manifest.json", checksum(out, [p for p in out.rglob("*") if p.is_file()]))
    print("finished", round(time.perf_counter() - start, 3), flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--dev", action="store_true")
    args = parser.parse_args()
    run(args.output, args.dev)
