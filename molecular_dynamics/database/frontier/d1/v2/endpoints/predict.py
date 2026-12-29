"""Anonymous endpoint predictions. Never import a judge or open a sealed reference."""

import argparse
import json
import platform
from datetime import datetime
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from ...v1 import model, panel
from .. import correlated

HERE = Path(__file__).resolve().parent
B3 = panel.BASE / "b3/v1"
TRAIN = panel.HERE / "runs/2026-12-29-D1-001"
SUITES = {"panel": ("q", 5), "replication": ("x", 4), "midrange": ("m", 3)}
METHODS = ("independent", "correlated")
ID = "2026-12-29-D1-B02"


def cases():
    for suite, (letter, n) in SUITES.items():
        for i in range(1, n + 1):
            yield suite, f"{letter}{i:02d}"


def current():
    meta = json.loads((TRAIN / "freeze.json").read_text())
    source = {k: meta["files"][k] for k in ("weights.npz", "split.json")}
    panel.check(TRAIN, source)
    files = [
        Path(__file__),
        HERE / "protocol.md",
        Path(model.__file__),
        Path(correlated.__file__),
        Path(panel.__file__),
        TRAIN / "freeze.json",
    ]
    return dict(
        training=source,
        code={str(p.relative_to(panel.ROOT)): panel.sha(p) for p in files},
        starts={q: panel.sha(B3 / s / "public" / f"{q}.npy") for s, q in cases()},
    )


def anonymous(a):
    x = model.encode(a, "A" * len(a))
    x[:, 5:] = 1 / 20
    return x


def predict(out):
    start, cpu = perf_counter(), process_time()
    out.mkdir(parents=True, exist_ok=False)
    src = current()
    folds = json.loads((TRAIN / "split.json").read_text())
    if len(folds) != 4 or model.N != 32 or panel.SEEDS != (17, 29, 43):
        raise ValueError("Unexpected training or decoding parameters")
    arrays, ledger = {}, []
    with np.load(TRAIN / "weights.npz", allow_pickle=False) as weights:
        for suite, q in cases():
            a = np.load(B3 / suite / "public" / f"{q}.npy", allow_pickle=False)
            x = anonymous(a)
            for arm in panel.ARMS:
                for seed in panel.SEEDS:
                    for method in METHODS:
                        t, c = perf_counter(), process_time()
                        w = np.mean([weights[f"{f}__{arm}__{seed}"] for f in folds], axis=0)
                        if method == "independent":
                            xyz = model.generate(a, x, w, seed)
                        else:
                            xyz = correlated.generate(a, x, w, seed, rho=0.5)
                        if xyz.shape != (32, len(a), 3) or not np.isfinite(xyz).all():
                            raise ValueError("Malformed output")
                        arrays[f"{q}__{method}__{arm}__{seed}"] = xyz.astype(np.float32)
                        ledger.append(
                            dict(
                                suite=suite,
                                case=q,
                                arm=arm,
                                seed=seed,
                                method=method,
                                frames=len(xyz),
                                residues=len(a),
                                wall_s=perf_counter() - t,
                                cpu_s=process_time() - c,
                            )
                        )
    if current() != src:
        raise ValueError("Prediction source changed")
    np.savez_compressed(out / "predictions.npz", **arrays)
    panel.table(out / "jobs.csv", ledger)
    panel.dump(
        out / "freeze.json",
        dict(
            inputs=src,
            files={k: panel.sha(out / k) for k in ("predictions.npz", "jobs.csv")},
            python=platform.python_version(),
            numpy=np.__version__,
            device="CPU",
            frozen=datetime.now().astimezone().isoformat(),
            wall_s=perf_counter() - start,
            cpu_s=process_time() - cpu,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, nargs="?", default=HERE / ID)
    predict(p.parse_args().out)
