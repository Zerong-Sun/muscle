"""Stage 1. Generate the private scenario map and the anonymous training packets."""

import platform
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import reference
from design import (
    BOOT,
    EXTRA,
    GRID,
    HERE,
    LAGS,
    LIMITS,
    MIN_EVENTS,
    REPS,
    SIM,
    TEST,
    TIMES,
    TRAIN,
    UNIT,
    VERSION,
    contexts,
)

from archive import save_json, sha, timer

SEED = 20261229032
CASES = (
    "null",
    "triple_match",
    "triple_early",
    "triple_late",
    "triple_mixed",
    "memory_match",
    "memory_early",
    "memory_late",
    "memory_mixed",
)
TWIN = "outside"
PUBLIC = ("archive.py", "design.py", "estimate.py", "process.py", "blind.py")


def source_files():
    return [
        HERE / name
        for name in (
            *PUBLIC,
            "panel.py",
            "reference.py",
            "measure.py",
            "judge.py",
            "PROTOCOL.md",
            "../v1/benchmark.py",
            "../v1/storage.py",
        )
    ]


def stream(case, repeat, phase, dev=False):
    slot = (CASES + (TWIN,)).index(case)
    return np.random.default_rng([SEED, slot, repeat, phase, int(dev)])


def truth(case, rep, dev=False):
    family = "double" if case in ("null", TWIN) else case.split("_")[0]
    n = 2 if family == "double" else 3
    ctx = contexts(n)
    rates = reference.hazard(family, ctx)
    r = stream(case, rep, 0, dev)
    cuts = np.zeros(n)
    if case == TWIN:
        cuts[0] = 15.0
        rates[np.array(ctx)[:, 0] == 0, 1] *= 5.0
    elif n == 3:
        change = case.split("_")[1]
        early, late = r.uniform(0.65, 1.35), r.uniform(2.65, 3.45)
        if change == "mixed":
            cuts = r.permutation([early, r.uniform(1.8, 2.2), late])
        else:
            cuts[:] = {"match": 2.0, "early": early, "late": late}[change]
    return ctx, rates, cuts


def labels(cuts, ctx):
    return cuts[np.asarray(ctx)[:, 0]]


def packets(out):
    (out / "train").mkdir()
    public, private = {}, {}
    order = stream("null", 0, 7).permutation(REPS * len(CASES))
    for i, slot in enumerate(order):
        case, rep = CASES[slot // REPS], int(slot % REPS)
        key = f"p{i:03d}"
        with timer(out, "generate_training", key):
            ctx, rates, cuts = truth(case, rep)
            raw = reference.training(stream(case, rep, 1), rates, labels(cuts, ctx), TRAIN, EXTRA)
            if case == "null":
                _, alt, shifted = truth(TWIN, rep)
                other = reference.training(
                    stream(case, rep, 1), alt, labels(shifted, ctx), TRAIN, EXTRA
                )
                for name in raw:
                    np.testing.assert_array_equal(raw[name], other[name])
            path = out / "train" / f"{key}.npz"
            np.savez_compressed(path, **raw)
            public[key] = dict(
                n=len(cuts),
                history=case.startswith("memory"),
                seed=int(stream(case, rep, 2).integers(2**60)),
                sha256=sha(path),
            )
            private[key] = dict(case=case, repeat=rep, truth=cuts.tolist())
    save_json(out / "tasks.json", public)
    save_json(out / "private.json", private)


def stage(out):
    out.mkdir(parents=True, exist_ok=False)
    save_json(
        out / "environment.json",
        dict(
            python=platform.python_version(),
            numpy=np.__version__,
            system=platform.platform(),
            git_base=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=HERE, text=True
            ).strip(),
        ),
    )
    save_json(
        out / "design.json",
        dict(
            schema=VERSION,
            seed=SEED,
            unit=UNIT,
            train=TRAIN,
            extra=EXTRA,
            sim=SIM,
            test=TEST,
            reps=REPS,
            limits=LIMITS,
            times=TIMES,
            lags=LAGS,
            cuts=[GRID[0], GRID[-1], len(GRID)],
            minimum=MIN_EVENTS,
            bootstrap=BOOT,
            sources={str(p.relative_to(HERE)): sha(p) for p in source_files()},
        ),
    )
    packets(out)
    # The learning subprocess sees no case labels, true cut map, generator, or holdout.
    with TemporaryDirectory() as work:
        isolated = Path(work) / "v2"
        isolated.mkdir()
        (isolated.parent / "v1").mkdir()
        with timer(out, "stage_public_files"):
            for name in PUBLIC:
                shutil.copy2(HERE / name, isolated / name)
            shutil.copy2(HERE.parent / "v1/storage.py", isolated.parent / "v1/storage.py")
            shutil.copytree(out / "train", isolated / "train")
            shutil.copy2(out / "tasks.json", isolated / "tasks.json")
        try:
            subprocess.run(
                [sys.executable, "-E", "-s", "-B", "blind.py", "."], cwd=isolated, check=True
            )
        finally:
            if (isolated / "costs.csv").exists():
                shutil.copy2(isolated / "costs.csv", out / "learning_costs.csv")
        shutil.copytree(isolated / "predictions", out / "predictions")
        shutil.copy2(isolated / "predictions.json", out / "predictions.json")
    save_json(
        out / "freeze.json",
        {
            name: sha(out / name)
            for name in ["design.json", "private.json", "tasks.json", "predictions.json"]
        },
    )
    print("blind predictions frozen", sha(out / "freeze.json"), flush=True)


if __name__ == "__main__":
    stage(Path(sys.argv[1]))
