"""Independent two-budget replication of the weak, history-dependent case."""

import argparse
import platform
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from c3_run import blind, inspect, release, sources
from c3_score import decide, measure, paired_scores
from c3_shared import (
    AGES,
    ARCHIVE,
    HERE,
    THRESHOLDS,
    VERSION,
    checksum,
    read,
    rows,
    save_json,
    sha,
    table,
    timer,
    verify_files,
)
from c3_world import law, validation
from design import EXTRA, REPS, TEST, UNIT, contexts
from reference import training
from simulator import load_release

GROUP = "memory_weak"
DOSES = (1536, 6144)
ROOT = ARCHIVE.parent / "dose-003"
SEED = 20261229034
OFFSET = 1000


def extra_code():
    return {name: sha(HERE / name) for name in ("DOSE.md", "c3_dose.py")}


def prepare(out):
    (out / "train").mkdir()
    tasks, mapping, records = {}, {}, []
    order = iter(np.random.default_rng(SEED).permutation(REPS * len(DOSES)))
    for rep in range(REPS):
        with timer(out, "paired_training", GROUP, rep):
            ctx, rates, cuts = law(GROUP, OFFSET + rep)
            full = training(np.random.default_rng([SEED, rep, 1]), rates, cuts, max(DOSES), EXTRA)
            seed = int(np.random.default_rng([SEED, rep, 2]).integers(2**60))
            for dose in DOSES:
                key = f"d{next(order):03d}"
                packet = {k: np.column_stack([x[:, :dose], x[:, -EXTRA:]]) for k, x in full.items()}
                path = out / "train" / f"{key}.npz"
                np.savez_compressed(path, **packet)
                tasks[key] = dict(sha256=sha(path), n=3, seed=seed)
                mapping[key] = dict(world=GROUP, variant=f"n{dose}", repeat=rep, cuts=cuts.tolist())
                known = packet["known"]
                dest = packet["dest"]
                records.append(
                    dict(
                        id=key,
                        repeat=rep,
                        dose=dose,
                        known=int(known.sum()),
                        right=int((known & (dest < 0)).sum()),
                        unknown=int((~known).sum()),
                    )
                )
    save_json(out / "tasks.json", dict(sorted(tasks.items())))
    save_json(out / "mapping.json", mapping)
    table(out / "exposure.csv", records)


def inputs(out):
    _, mapping = inspect(out)
    if read(out / "design.json")["extra_code"] != extra_code():
        raise ValueError("changed dose experiment")
    if len(mapping) != 2 * REPS:
        raise ValueError("wrong task count")
    return mapping


def judge(out, stage):
    mapping = inputs(out)
    dest = out / stage
    dest.mkdir()
    (dest / "launches").mkdir()
    if stage == "test":
        verify_files(out, read(out / "calibration.json"))
    trials, ages, curves = [], [], []
    for rep in range(REPS):
        with timer(out, stage + "_reference", GROUP, rep):
            file = dest / "launches" / f"{rep:02}.npz"
            np.savez_compressed(file, **validation(GROUP, OFFSET + rep, stage))
            with np.load(file) as ref:
                data = dict(ref)
        for key, meta in mapping.items():
            if meta["repeat"] != rep:
                continue
            group = GROUP + "/" + meta["variant"]
            with timer(out, stage + "_evaluate", group, rep):
                with np.load(out / "forecasts" / f"{key}.npz") as pred:
                    r, local, points = measure(key, group, rep, contexts(3), dict(pred), data)
                trials.append(r)
                ages.extend(local)
                curves.extend(points)
    with timer(out, stage + "_summary"):
        scores = paired_scores(trials, SEED + 55)
        table(dest / "trials.csv", trials)
        table(dest / "conditional.csv", ages)
        table(dest / "survival.csv", curves)
        table(dest / "scores.csv", scores)
        save_json(dest / "gate.json", decide(trials, ages, scores))
    save_json(
        out / (stage + ".json"),
        checksum(out, [out / "freeze.json", *[p for p in dest.rglob("*") if p.is_file()]]),
    )


def run(out):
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
            extra_code=extra_code(),
            version=VERSION,
            world=GROUP,
            offset=OFFSET,
            seed=SEED,
            doses=DOSES,
            reps=REPS,
            test=TEST,
            ages=AGES,
            thresholds=THRESHOLDS,
            unit=UNIT,
        ),
    )
    prepare(out)
    blind(out)
    print("frozen", sha(out / "freeze.json"), flush=True)
    for stage in ("calibration", "test"):
        judge(out, stage)
        print(stage, sha(out / (stage + ".json")), flush=True)
    with timer(out, "release"):
        release(out)
    save_json(out / "manifest.json", checksum(out, [p for p in out.rglob("*") if p.is_file()]))
    print("finished", round(time.perf_counter() - start, 3), flush=True)


def verify(out):
    index = read(out / "manifest.json")
    verify_files(out, index)
    mapping = inputs(out)
    groups = {GROUP + f"/n{x}" for x in DOSES}
    doc = load_release(out)
    gates = []
    for stage in ("calibration", "test"):
        verify_files(out, read(out / (stage + ".json")))
        gate = read(out / stage / "gate.json")
        if gate.keys() != groups or len(rows(out / stage / "trials.csv")) != 2 * REPS:
            raise ValueError("invalid comparison")
        gates.append(gate)
    for rep in range(REPS):
        pair = [doc["systems"][f"{GROUP}/n{n}"]["trials"][rep] for n in DOSES]
        packets = [out / "train" / (r["id"] + ".npz") for r in pair]
        with np.load(packets[0]) as a, np.load(packets[1]) as b:
            for key in a.files:
                np.testing.assert_array_equal(a[key][:, : DOSES[0]], b[key][:, : DOSES[0]])
                np.testing.assert_array_equal(a[key][:, -EXTRA:], b[key][:, -EXTRA:])
        for group in groups:
            item = doc["systems"][group]["trials"][rep]
            info = mapping[item["id"]]
            modes = ("abstain", "exit_only", "joint")
            a, b = [g[group][rep] for g in gates]
            mode = min(a["mode"], b["mode"], key=modes.index)
            if (
                mode != item["mode"]
                or item["id"] != a["id"]
                or a["id"] != b["id"]
                or info["repeat"] != rep
                or group != info["world"] + "/" + info["variant"]
                or item["residual"] != [p for p in a["residual"] if p in b["residual"]]
            ):
                raise ValueError("permission or pairing mismatch")
            with np.load(out / "forecasts" / (item["id"] + ".npz")) as f:
                for key in ("rates", "cuts", "exit"):
                    if key in item:
                        np.testing.assert_array_equal(item[key], f[key])
    print("verified", len(index), "files and all paired permissions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if args.output:
        run(args.output)
    verify(args.output or ROOT)
    if args.replay:
        from check_c3 import compare

        with tempfile.TemporaryDirectory() as tmp:
            new = Path(tmp) / "repeat"
            run(new)
            compare(ROOT, new, {"manifest.json", "environment.json", "costs.csv", "fit_costs.csv"})
            print("Paired replay matched")
