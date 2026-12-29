"""Create a write-once, hash-bound set of predictions before validation."""

import csv
import hashlib
import json
import platform
import subprocess
import time
from contextlib import contextmanager
from datetime import datetime

import numpy as np

from .fit import MissingSupport, fit_batch, projected, valid
from .model import CFG, HERE, fragments, moments, process, stream


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, obj):
    with path.open("x") as out:
        json.dump(obj, out, ensure_ascii=False, indent=2, allow_nan=False)
        out.write("\n")


def write_table(path, rows):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def source_files():
    files = sorted(HERE.glob("*.py")) + [HERE / "protocol.json", HERE / "PROTOCOL.md"]
    return {f.name: digest(f) for f in files}


@contextmanager
def cost(out, phase, name="all", repeat=None):
    wall = time.perf_counter()
    cpu = time.process_time()
    usage = dict(launches=0, steps=0, status="ok")
    try:
        yield usage
    except Exception:
        usage["status"] = "error"
        raise
    finally:
        row = dict(
            phase=phase,
            system=name,
            repeat=repeat,
            **usage,
            wall_s=f"{time.perf_counter() - wall:.8f}",
            cpu_s=f"{time.process_time() - cpu:.8f}",
            gpu_s=0,
            fee="unknown",
        )
        path = out / "costs.csv"
        with path.open("a", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
            if not f.tell():
                writer.writeheader()
            writer.writerow(row)


def train(name, repeat):
    labels, p, _ = process(name)
    starts = np.flatnonzero(~(labels.b | labels.withheld))
    paths = fragments(p, starts, CFG["train_per_origin"], CFG["train_lag"], stream(name, 1, repeat))
    counts, fits = fit_batch(labels, paths)
    arrays = {"edges": counts}
    for method, fit in fits.items():
        for key, value in fit.items():
            arrays[f"{method}_{key}"] = value
        arrays[f"{method}_valid"] = valid(labels, fit["q"], fit["m"])
    # Negative control. Deleting entire crossing fragments preserves all other clocks.
    if name == "double":
        cross = ((paths[:, :-1] == 11) & (paths[:, 1:] == 12)).any(axis=1)
        try:
            fit_batch(labels, paths[~cross])
        except MissingSupport as error:
            if "no observed route" not in str(error):
                raise
            arrays["gap_removed"] = cross.sum()
        else:
            raise AssertionError("disconnected sample was accepted")
    # Shuffle all post-origin frames without changing their joint histogram.
    shuffled = paths.copy()
    shuffled[:, 1:] = (
        stream(name, 2, repeat).permutation(paths[:, 1:].ravel()).reshape(paths[:, 1:].shape)
    )
    negative = projected(labels, moments(labels, shuffled), "galerkin")
    for key in ("q", "m"):
        arrays[f"shuffle_{key}"] = negative[key]
    return arrays, len(paths)


def predict(out):
    out.mkdir(parents=True, exist_ok=False)
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True)
    metadata = dict(
        started=datetime.now().astimezone().isoformat(),
        git_base=git.stdout.strip() or "unavailable",
        python=platform.python_version(),
        platform=platform.platform(),
        numpy=np.__version__,
        sources=source_files(),
        protocol=CFG,
    )
    write_json(out / "inputs.json", metadata)
    arrays = {}
    for name in CFG["systems"]:
        labels, _, mu = process(name)
        arrays.update(
            {
                f"{name}_index": labels.index,
                f"{name}_direction": labels.direction,
                f"{name}_mu": mu,
                f"{name}_dt": labels.dt,
            }
        )
        batches = []
        for repeat in range(CFG["fit_seeds"]):
            with cost(out, "train", name, repeat) as used:
                batch, n = train(name, repeat)
                used.update(launches=n, steps=n * CFG["train_lag"])
                batches.append(batch)
        for key in batches[0]:
            arrays[f"{name}_{key}"] = np.stack([b[key] for b in batches])
    with cost(out, "freeze"):
        np.savez_compressed(out / "operator.npz", **arrays)
        write_json(
            out / "frozen.json",
            {
                "frozen": datetime.now().astimezone().isoformat(),
                "inputs": digest(out / "inputs.json"),
                "predictions": digest(out / "operator.npz"),
            },
        )


def check_freeze(out):
    frozen = json.loads((out / "frozen.json").read_text())
    if frozen["predictions"] != digest(out / "operator.npz") or frozen["inputs"] != digest(
        out / "inputs.json"
    ):
        raise ValueError("frozen prediction or metadata changed")
    inputs = json.loads((out / "inputs.json").read_text())
    if inputs["protocol"] != CFG or inputs["sources"] != source_files():
        raise ValueError("version mismatch")
