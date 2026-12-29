"""Paired AR(1) sampling at fixed v1 weights. Fit never opens scoring data."""

import json
from datetime import datetime
from pathlib import Path
from time import perf_counter, process_time
import numpy as np

from ..v1 import model, panel, train

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "v1/runs/2026-12-29-D1-001"
RHO = 0.5


def noise(a, z, rho=RHO):
    """Transport a stationary unit Gaussian to the next local frame by a rotation."""
    if abs(rho) >= 1:
        raise ValueError("nonstationary")
    axes = model.basis(a)
    y = np.einsum("nik,ikj->nij", z, axes)
    for i in range(1, len(a)):
        y[:, i] = rho * y[:, i - 1] + np.sqrt(1 - rho**2) * y[:, i]
    return np.einsum("nij,ikj->nik", y, axes)


def generate(a, x, w, seed, flow=False, rho=RHO, scale=1.0):
    z = np.random.default_rng(seed + 10000).normal(size=(model.N, len(a), 3))
    z = noise(a, z, rho)
    if flow:
        features = np.tile(x, (model.N, 1))
        state = z.reshape(-1, 3).copy()
        for k in range(16):
            state += model.design(features, k / 16, state) @ w / 16
        z = state.reshape(z.shape)
    else:
        mean, moment = np.split(x @ w, 2, axis=1)
        z = mean + np.sqrt(np.maximum(moment - mean**2, 0)) * z
    return model.project(a, z * scale)


def sample(out):
    freeze = json.loads((OLD / "freeze.json").read_text())
    panel.check(OLD, freeze["files"])
    out.mkdir(parents=True)
    for name in ("jobs.csv", "split.json"):
        (out / name).write_bytes((OLD / name).read_bytes())
    saved, ledger = {}, []
    with (
        np.load(OLD / "panel.npz") as data,
        np.load(OLD / "weights.npz") as w,
        np.load(OLD / "predictions.npz") as old,
    ):
        for job in panel.read(out / "jobs.csv"):
            t, c = perf_counter(), process_time()
            method = job["method"]
            for d in job["test"].split("|"):
                name = f"{d}__{job['label']}__{job['seed']}"
                if method in ("copy", "nearest"):
                    saved[name] = old[name]
                else:
                    a, x = train.query(data, d, method == "esm")
                    p = generate(a, x, w[job["job"]], int(job["seed"]), method == "flow")
                    saved[name] = p.astype(np.float32)
            ledger.append(
                dict(
                    job=job["job"],
                    status="reuse" if method in ("copy", "nearest") else "decode",
                    wall_s=perf_counter() - t,
                    cpu_s=process_time() - c,
                )
            )
        if set(saved) != set(old.files):
            raise ValueError("coverage")
    panel.table(out / "decode.csv", ledger)
    np.savez_compressed(out / "predictions.npz", **saved)
    files = {p.name: panel.sha(p) for p in sorted(out.iterdir())}
    panel.dump(
        out / "freeze.json",
        dict(
            frozen=datetime.now().astimezone().isoformat(),
            rho=RHO,
            v1_sha256=panel.sha(OLD / "freeze.json"),
            code=panel.sha(Path(__file__)),
            files=files,
            predictions_sha256=files["predictions.npz"],
        ),
    )


if __name__ == "__main__":
    import sys

    sample(Path(sys.argv[1]))
