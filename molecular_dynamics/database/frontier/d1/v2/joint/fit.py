"""Generate synthetic training evidence, seal model states and forecasts. No held labels here."""

import argparse
import csv
import json
import platform
from datetime import datetime
from hashlib import sha256
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from . import model, process

HERE = Path(__file__).resolve().parent
RUN = HERE / "2026-12-29-D1-J01"


def file_hash(p):
    return sha256(p.read_bytes()).hexdigest()


def write_json(path, data):
    with path.open("x") as stream:
        print(json.dumps(data, allow_nan=False), file=stream)


def table(path, rows):
    with path.open("x", newline="") as stream:
        keys = list(dict.fromkeys(k for row in rows for k in row))
        wr = csv.DictWriter(stream, keys, lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def count(budget, arm):
    fee = model.FEES[arm]
    return model.MATCH[budget] // (fee if budget == "cost" else 1)


def evidence(batch, arm, n):
    """Mask each evidence source *before* computing training statistics."""
    use = model.masks(arm)
    local = batch["local"][:n]
    static = np.full(n, -2.0)
    sources = [static, None, None]
    if arm != "G0":
        sources = [np.r_[static, local[:, 0]], local[:, 1], None]
    if arm not in ("G0", "G1"):
        sources[2] = batch["raw" if arm == "G5-raw" else "corrected"][:n]
    moments = np.array([np.nan if v is None else (v**k).mean() for k in (1, 2) for v in sources])
    rec = dict(moments=moments)
    if use["population"]:
        rec["population"] = np.bincount(batch["occupancy"][:n], minlength=3) / n
    if use["experiment"]:
        rec.update(measurement=batch["forward"][:n].mean(), observable=process.F)
    if use["time"]:
        trajectory = batch["shuffled" if arm == "G5-time" else "paths"][:n]
        rec["counts"] = process.counts(trajectory, batch["entry"][:n])
        rec["no_exit"] = int(np.all(np.diff(trajectory, axis=1) == 0, axis=1).sum())
        rec["censored_final"] = int((trajectory[:, -2] == trajectory[:, -1]).sum())
    return rec


def charge(t, c, **fields):
    return dict(**fields, wall_s=perf_counter() - t, cpu_s=process_time() - c)


def train(out):
    start, first = perf_counter(), process_time()
    out.mkdir(parents=True, exist_ok=False)
    all_data, models, forecasts = {}, {}, {}
    ledger, curve, clocks = [], [], []
    for seed in model.SEEDS:
        t, c = perf_counter(), process_time()
        batch = {u: process.draw(seed, u, max(model.MATCH.values())) for u in process.TRAIN}
        for u, b in batch.items():
            all_data.update({f"{seed}_{u}_{field}": x for field, x in b.items()})
        clocks.append(charge(t, c, job=str(seed), stage="shared_generation"))
        init = sha256(model.initial(seed).tobytes()).hexdigest()
        for budget in model.MATCH:
            for arm, fee in model.FEES.items():
                key = f"{budget}/{arm}/{seed}"
                n = count(budget, arm)
                t, c = perf_counter(), process_time()
                examples = {u: evidence(b, arm, n) for u, b in batch.items()}
                stats = [r["counts"] for r in examples.values() if "counts" in r]
                job = dict(
                    job=key,
                    budget=budget,
                    arm=arm,
                    seed=seed,
                    initial_sha256=init,
                    parameters=model.initial(seed).size,
                    updates=model.UPDATES,
                    packets=n * len(examples),
                    packet_fee=fee,
                    total_units=n * fee * len(examples),
                    **model.masks(arm),
                    ticks=sum(s[0].sum() for s in stats) if stats else None,
                    exits=sum(s[1].sum() for s in stats) if stats else None,
                    no_exit=sum(r["no_exit"] for r in examples.values()) if stats else None,
                    censored_final=sum(r["censored_final"] for r in examples.values())
                    if stats
                    else None,
                )
                ledger.append(job)
                trained, loss = model.fit(examples, arm, seed)
                models[key] = trained
                curve.extend(dict(job=key, **r) for r in loss)
                clocks.append(charge(t, c, job=key, stage="prepare_and_fit"))
                t, c = perf_counter(), process_time()
                forecasts[key] = [model.predict(trained, u, seed) for u in process.TEST]
                clocks.append(charge(t, c, job=key, stage="predict"))
    table(out / "jobs.csv", ledger)
    table(out / "loss.csv", curve)
    table(out / "costs.csv", clocks)
    write_json(out / "models.json", models)
    write_json(out / "predictions.json", forecasts)
    np.savez_compressed(out / "training.npz", **all_data)
    frozen = dict(
        files={p.name: file_hash(p) for p in sorted(out.iterdir())},
        code={p: file_hash(HERE / p) for p in ("model.py", "process.py", "fit.py", "protocol.md")},
        frozen=datetime.now().astimezone().isoformat(),
        python=platform.python_version(),
        numpy=np.__version__,
        training=process.TRAIN,
        held=process.TEST,
        seeds=model.SEEDS,
        draws_per_supported_state=model.SAMPLES,
        **charge(start, first),
    )
    write_json(out / "freeze.json", frozen)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, nargs="?", default=RUN)
    train(p.parse_args().out)
