"""Post hoc structural transfer check. The predict command reads only public A and fixed weights."""

import argparse
import json
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from ..panel import ARMS, BASE, HERE, SEEDS, check, dump, sha, table

PANEL = BASE / "b3/v1/panel"
RUN = HERE / "runs/2026-12-29-D1-001"
CASES = [f"q{n:02d}" for n in range(1, 6)]


def predict(out):
    from .. import model

    t, c = perf_counter(), process_time()
    out.mkdir(parents=True, exist_ok=False)
    meta = json.loads((RUN / "freeze.json").read_text())
    check(RUN, {k: meta["files"][k] for k in ("weights.npz", "split.json")})
    folds = json.loads((RUN / "split.json").read_text())
    arrays, times, starts = {}, [], {}
    with np.load(RUN / "weights.npz") as weights:
        for q in CASES:
            p = PANEL / "public" / (q + ".npy")
            starts[q] = sha(p)
            a = np.load(p)
            # No residue identity is available. Replace the entire one-hot block by its
            # uniform expectation before inference. Never infer the sequence from a target.
            x = model.encode(a, "A" * len(a))
            x[:, 5:] = 1 / 20
            for arm in ARMS:
                for seed in SEEDS:
                    begin, cpu = perf_counter(), process_time()
                    w = np.mean([weights[f"{f}__{arm}__{seed}"] for f in folds], axis=0)
                    arrays[f"{q}__{arm}__{seed}"] = model.generate(a, x, w, seed).astype(np.float32)
                    times.append(
                        dict(
                            case=q,
                            arm=arm,
                            seed=seed,
                            wall_s=perf_counter() - begin,
                            cpu_s=process_time() - cpu,
                        )
                    )
    np.savez_compressed(out / "predictions.npz", **arrays)
    table(out / "jobs.csv", times)
    dump(
        out / "freeze.json",
        dict(
            files={k: sha(out / k) for k in ("predictions.npz", "jobs.csv")},
            weights=sha(RUN / "weights.npz"),
            code=sha(Path(__file__)),
            model=sha(HERE / "model.py"),
            starts=starts,
            seal=sha(PANEL / "seal.sha256"),
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
        ),
    )


def score(out, verify=False):
    from ....b3.v1.panel import judge

    t, c = perf_counter(), process_time()
    meta = json.loads((out / "freeze.json").read_text())
    check(out, meta["files"])
    check(PANEL, {"seal.sha256": meta["seal"]})
    check(
        PANEL,
        {
            name: s
            for s, name in (
                line.split() for line in (PANEL / "seal.sha256").read_text().splitlines()
            )
        },
    )
    check(HERE, {"endpoints/probe.py": meta["code"], "model.py": meta["model"]})
    check(RUN, {"weights.npz": meta["weights"]})
    rows = []
    with np.load(out / "predictions.npz") as arrays:
        for q in CASES:
            check(PANEL / "public", {q + ".npy": meta["starts"][q]})
            for arm in ARMS:
                for seed in SEEDS:
                    x = arrays[f"{q}__{arm}__{seed}"].astype(float)
                    kind, match, rmsd = judge.judge(q, x)
                    bonds = np.linalg.norm(np.diff(x, axis=1), axis=-1)
                    i, j = np.triu_indices(x.shape[1], 2)
                    valid = (
                        (bonds.min(1) >= 0.27)
                        & (bonds.max(1) <= 0.46)
                        & (np.linalg.norm(x[:, i] - x[:, j], axis=-1).min(1) > 0.25)
                    )
                    rows.append(
                        dict(
                            case=q,
                            arm=arm,
                            seed=seed,
                            kind=kind,
                            frames=len(x),
                            valid=valid.sum(),
                            best_rmsd_nm=rmsd.min(),
                            geometric_hits=(match & valid).sum() if kind == "positive" else "",
                            outside_control=(~match & valid).sum() if kind == "control" else "",
                        )
                    )
    if verify:
        from tempfile import TemporaryDirectory

        with TemporaryDirectory() as td:
            table(Path(td) / "scores.csv", rows)
            proof = json.loads((out / "receipt.json").read_text())
            check(out, proof["files"])
            check(Path(td), {"scores.csv": proof["files"]["scores.csv"]})
    else:
        table(out / "scores.csv", rows)
        dump(
            out / "receipt.json",
            dict(
                files={k: sha(out / k) for k in ("scores.csv", "freeze.json")},
                wall_s=perf_counter() - t,
                cpu_s=process_time() - c,
            ),
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["predict", "score", "verify"])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    if args.command == "predict":
        predict(args.out)
    else:
        score(args.out, args.command == "verify")
