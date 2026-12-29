"""Archive completed full-atom runs as C-alpha ensembles and score without OpenMM.

python summarize.py data runs output [domain ...]
All stages of an operation carry its full cold-start cost, not partial costs.
Long references are alternative accuracy targets only. No timing comparison
is made across different physical models, output rates or hardware.
"""
import csv
import gzip
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import re
import sys

for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from assess import evaluate, diagnose


STOCK = Path(__file__).resolve().parents[3] / "gpu/results/v1"
STAGES = ("raw", "placed", "pilot", "xyz")


def table(path, rows):
    # Different targets have different numbers of ref_* columns. Keep them all.
    fields = list(dict.fromkeys(k for row in rows for k in row))
    def write(stream):
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if path.suffix == ".gz":
        with path.open("wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
                write(stream)
    else:
        with path.open("w", encoding="utf-8", newline="") as stream:
            write(stream)


def cost(path):
    value = float(path.read_text())
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"Invalid process timing in {path}")
    return value


def villin():
    ca = np.array(json.loads((STOCK / "system.json").read_text())["ca"])
    refs, walls, starts = [], [], []
    for seed in (101, 202):
        prefix = STOCK / f"ns_stock_{seed}"
        with np.load(prefix.with_suffix(".frames.npz")) as z:
            frames = z["x"].astype(float)
        with prefix.with_suffix(".csv").open() as f:
            hashes = {int(r["step"]):r["x"] for r in csv.DictReader(f)}
        if frames.shape != (21,8867,3) or any(sha256(x.tobytes()).hexdigest() != hashes[25000*k]
                                              for k,x in enumerate(frames)):
            raise ValueError(f"Broken stock archive for {seed}")
        starts.append(frames[0, ca])
        refs.append(frames[1:, ca])
        clock = re.search(r"(?m)^\s*([\d.]+)\s+real\b", prefix.with_suffix(".log").read_text())
        if clock is None:
            raise ValueError(f"No wall time in {prefix}.log")
        walls.append(float(clock.group(1)))
    np.testing.assert_array_equal(starts[0], starts[1])
    return ca, starts[0], np.stack(refs), 0., min(walls)


def baseline(folder):
    if folder.name == "villin":
        return villin()
    with np.load(folder / "prep.npz") as z:
        ca = z["ca"]
        initial = z["x0"][ca]
    prep = cost(folder / "prep.cost")
    refs, costs = [], []
    for tag in ("ref1", "ref2"):
        with np.load(folder / f"{tag}.npz") as z:
            np.testing.assert_array_equal(ca, z["ca"])
            # baseline.py records only after the first step block. No t=0 frame.
            x = z["xyz"][:, ca]
            if x.shape != (50, len(ca), 3):
                raise ValueError(f"Expected 50 post-integration frames in {folder}/{tag}.npz")
            refs.append(x)
        costs.append(cost(folder / f"{tag}.cost"))
    return ca, initial, np.stack(refs), prep, prep + min(costs)


def complete(folder):
    for file in sorted(folder.glob("*.npz")):
        if file.stem == "prep" or file.stem.startswith("ref"):
            continue
        if not all(file.with_suffix(s).is_file() for s in (".cost", ".json")):
            print("Ignoring incomplete operation", file, file=sys.stderr)
            continue
        meta = json.loads(file.with_suffix(".json").read_text())
        if meta.get("op", file.stem) != file.stem or meta.get("name", folder.name) != folder.name:
            raise ValueError(f"Operation metadata mismatch: {file}")
        yield file


def ensemble(file, ca):
    with np.load(file) as z:
        np.testing.assert_array_equal(z["ca"], ca)
        views = {stage:z[stage][:,ca] for stage in STAGES}
        views.update(x0=z["x0"][ca], start_weights=z["start_weights"], weights=z["weights"])
    return views


def score(name, op, views, targets, prep_s, run_s, ref_s, scores, pairs, residues):
    cold_s = prep_s+run_s
    for target, (initial, refs) in targets.items():
        local = target == "local"
        for stage in STAGES:
            tag = dict(domain=name, op=op, stage=stage, target=target)
            frames = views[stage]
            weights = views["weights" if stage == "xyz" else "start_weights"]
            metrics, p, r = evaluate(initial, frames, weights, refs)
            diagnostic = {}
            if stage == "xyz":
                diagnostic = diagnose(initial, frames, refs)
                pairs.extend(dict(**tag, **row) for row in p)
                residues.extend(dict(**tag, **row) for row in r)
            scores.append(dict(**tag, prep_s=prep_s, run_s=run_s, cold_s=cold_s,
                               ref_s=ref_s if local else None,
                               speedup=ref_s/cold_s if local else None,
                               pass100=int(metrics["pass_all"] and ref_s >= 100*cold_s) if local else None,
                               **metrics, **diagnostic))


def summarize(data, runs, output, domains=()):
    output.mkdir(parents=True, exist_ok=True)
    scores, pairs, residues, arrays = [], [], [], {}
    names = list(dict.fromkeys(domains)) or sorted(f.name for f in runs.iterdir() if f.is_dir())
    for name in names:
        folder = runs / name
        if not folder.is_dir():
            raise FileNotFoundError(folder)
        files = list(complete(folder))
        if not files:
            print("No completed operations:", name, file=sys.stderr)
            continue
        ca, initial, local, prep_s, ref_s = baseline(folder)
        arrays[name+"_initial"] = initial
        arrays[name+"_refs"] = local
        arrays[name+"_ca"] = ca
        targets = {"local":(initial, local)}
        if name != "villin":
            with np.load(data / (name+".npz")) as z:
                base, refs = z["initial"], z["refs"]
            if base.shape != initial.shape or refs.shape != (5,400,len(ca),3):
                raise ValueError(f"Invalid long references for {name}")
            arrays[name+"_long_initial"] = base
            targets["long"] = (base, refs)
        for file in files:
            op = file.stem
            views = ensemble(file, ca)
            arrays.update({f"{name}_{op}_{key}":value for key,value in views.items()})
            score(name, op, views, targets, prep_s, cost(file.with_suffix(".cost")), ref_s,
                  scores, pairs, residues)
            print(name, op, "evaluated", flush=True)
    if not scores:
        raise ValueError("No completed algorithms to summarize")
    np.savez_compressed(output / "conformations.npz", **arrays)
    table(output / "scores.csv", scores)
    table(output / "pairs.csv.gz", pairs)
    table(output / "residues.csv.gz", residues)
    print(len(scores), "scores,", len(pairs), "contacts,", len(residues), "residues")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit("Usage: python summarize.py data runs output [domain ...]")
    summarize(*(Path(arg).resolve() for arg in sys.argv[1:4]), domains=sys.argv[4:])
