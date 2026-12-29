"""Stage 1. Save only observations, frozen predictions, settings and checksums."""

import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
from predict import freeze_case
from protocol import (
    ARMS,
    BOOT,
    CURVE,
    CUT,
    LAGS,
    LIMITS,
    N_SIM,
    N_TEST,
    N_TRAIN,
    N_UNKNOWN,
    REPEATS,
    SEED,
    SYSTEMS,
    UNIT,
    VERSION,
    contexts,
)
from samples import observations
from storage import HERE, save_json, sha, timer


def pack(items):
    return {k: np.stack([row[k] for row in items]) for k in items[0]}


def freeze(out):
    out.mkdir(parents=True, exist_ok=False)
    settings = dict(
        version=VERSION,
        seed=SEED,
        repeats=REPEATS,
        train=N_TRAIN,
        test=N_TEST,
        unknown=N_UNKNOWN,
        forecast=N_SIM,
        unit=UNIT,
        cut=CUT,
        lags=LAGS,
        curve=CURVE,
        bootstrap=BOOT,
        limits=LIMITS,
        models=ARMS,
        contexts={s: contexts(n) for s, n in SYSTEMS.items()},
    )
    save_json(out / "protocol.json", settings)
    save_json(
        out / "environment.json",
        dict(
            python=platform.python_version(),
            numpy=np.__version__,
            machine=platform.machine(),
            platform=platform.platform(),
            git_base=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=HERE, text=True
            ).strip(),
        ),
    )
    for case in SYSTEMS:
        train = out / f"{case}_train.npz"
        with timer(out, "training_data", case):
            np.savez_compressed(train, **pack([observations(case, i) for i in range(REPEATS)]))
        with timer(out, "training_read", case):
            with np.load(train) as data:
                raw = dict(data)
        prediction = freeze_case(out, case, raw)
        with timer(out, "prediction_write", case):
            np.savez_compressed(out / f"{case}_frozen.npz", **prediction)
    save_json(
        out / "freeze.json",
        dict(
            files={p.name: sha(p) for p in sorted(out.iterdir()) if p.name != "costs.csv"},
            code={
                p.name: sha(p)
                for p in sorted([*HERE.glob("*.py"), HERE / "PROTOCOL.md"])
                if p.stem not in {"verify", "simulate", "plot"} and not p.name.startswith("test_")
            },
        ),
    )
    print("frozen", sha(out / "freeze.json"))


if __name__ == "__main__":
    freeze(Path(sys.argv[1]))
