"""A2-gated, retrospective training. Store every risk table before computing a test score."""

import argparse
import csv
import json
import platform
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

from ....a2.v1 import sources
from .predict import ARMS, HERE, PROFILES, SEEDS, SHAPE, key, labels, sha, sha_array

FRONT = HERE.parents[2]
ROOT = FRONT.parents[2]
DATA = FRONT / "internal/results/conformations.npz"
CLASS = FRONT / "d1/v1/classification.csv"
UPDATES, BATCH = 128, 512


def write_csv(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dump(path, item):
    with path.open("x") as f:
        print(json.dumps(item, ensure_ascii=False, indent=2, allow_nan=False), file=f)


def hashes(path):
    return {p.name: sha(p) for p in sorted(path.iterdir()) if p.is_file()}


def inputs():
    files = [
        CLASS,
        Path(sources.__file__),
        *sources.inputs(),
        HERE / "protocol.md",
        HERE / "predict.py",
        HERE / "score.py",
        HERE / "experiment.py",
    ]
    return {str(p.relative_to(ROOT)): sha(p) for p in sorted(set(files))}


def check(path, expected):
    for name, digest in expected.items():
        if sha(path / name) != digest:
            raise ValueError(f"input changed: {name}")


def validate(row, entry, rep):
    d = entry["root_id"]
    expected = dict(
        record_id=f"internal/{d}/ref{rep}",
        run_id=f"internal/{d}/ref{rep}",
        parent_id=f"internal/{d}/prep",
        domain=d,
        root_id=d,
        source="internal",
        topology=entry["topology"],
        family=entry["superfamily"],
        sequence_hash=entry["sequence_sha256"],
        kind="reference",
        temperature_K=320,
        force_field="ff14SB",
        solvent="OBC2",
        integrator="LangevinMiddle",
        timestep_ps=0.002,
        save_interval_ps=0.2,
        frames=50,
        frame_steps=list(range(100, 5001, 100)),
        offset=50 * (rep - 1),
        coordinate_unit="nm",
        array_key=d + "_refs",
        data_path=str(DATA.relative_to(ROOT)),
        bias="unbiased",
        continuous=True,
        valid_time=True,
        valid_population=False,
        valid_structure=True,
        valid_force=False,
        seed=21900 + rep,
        velocity_seed=21900 + rep,
        rejection_reason=None,
    )
    for name, value in expected.items():
        if row[name] != value:
            raise ValueError(f"{name} mismatch: {row['record_id']}")


def load():
    with CLASS.open() as f:
        classes = [r for r in csv.DictReader(f) if r["cath_domain"]]
    index = {r["record_id"]: r for r in sources.records()}
    domains, ledger = {}, []
    with np.load(DATA) as z:
        for entry in classes:
            d = entry["root_id"]
            prep = index[f"internal/{d}/prep"]
            a = z[d + "_initial"]
            if not prep["valid_structure"] or prep["coordinate_unit"] != "nm":
                raise ValueError("invalid preparation")
            for r in [prep, *(index[f"internal/{d}/ref{k}"] for k in (1, 2))]:
                if r is not prep:
                    validate(r, entry, int(r["method"][-1]))
                ledger.append(
                    {
                        k: r[k]
                        for k in (
                            "domain",
                            "topology",
                            "family",
                            "record_id",
                            "parent_id",
                            "seed",
                            "array_key",
                            "offset",
                            "frames",
                            "temperature_K",
                            "timestep_ps",
                            "save_interval_ps",
                            "coordinate_unit",
                            "valid_time",
                            "valid_population",
                            "valid_force",
                            "wall_s",
                        )
                    }
                )
            domains[d] = dict(fold=entry["topology"], length=len(a), initial_hash=sha_array(a))
    if len(domains) != 5 or len({item["fold"] for item in domains.values()}) != 4:
        raise ValueError("unexpected panel")
    return domains, ledger


def folds(domains):
    return {
        f: dict(
            train=sorted(d for d, v in domains.items() if v["fold"] != f),
            test=sorted(d for d, v in domains.items() if v["fold"] == f),
        )
        for f in sorted({v["fold"] for v in domains.values()})
    }


def runs(names, stride):
    with np.load(DATA) as z:
        for d in names:
            a = z[d + "_initial"]
            i, j = np.triu_indices(len(a), 4)
            base = np.linalg.norm(a[i] - a[j], axis=-1)
            keep = base < 0.95
            i, j = i[keep], j[keep]
            for rep, x in enumerate(z[d + "_refs"], 1):
                if x.shape != (50, len(a), 3) or not np.isfinite(x).all():
                    raise ValueError("malformed path")
                y = x[::stride]
                yield d, rep, np.linalg.norm(y[:, i] - y[:, j], axis=-1), base[keep], j - i <= 7


def intervals(distance, base, local):
    profile, band, starts = labels(distance, base, local)
    change = np.sign(np.diff(band, axis=0))
    return profile[:-1], np.where(change < 0, 1, 2 * change), starts


def training(paths, arm, seed, domains):
    groups = defaultdict(lambda: defaultdict(list))
    audit = []
    for d, rep, distance, base, local in paths:
        perm = np.arange(len(distance))
        if arm == "G5-time":
            rng = np.random.default_rng([seed, rep, int(domains[d]["initial_hash"][:8], 16)])
            perm = rng.permutation(perm)
            if not np.array_equal(distance[perm][np.argsort(perm)], distance):
                raise ValueError("static set changed")
        x, y, _ = intervals(distance[perm], base, local)
        groups[domains[d]["fold"]][d].append(np.column_stack([x.ravel(), y.ravel()]))
        audit.append(
            dict(
                domain=d,
                replica=rep,
                rows=x.size,
                frames=len(perm),
                exits=int((y > 0).sum()),
                static_sha256=sha_array(distance),
                order=" ".join(map(str, perm)),
            )
        )
    return [[np.stack(v) for v in g.values()] for g in groups.values()], audit


def design(arm):
    items = list(np.unravel_index(np.arange(PROFILES), SHAPE))
    if arm == "G4-no-history":
        items[0] = np.ones_like(items[0])
        items[-1] = np.zeros_like(items[-1])
    blocks = [np.ones((PROFILES, 1)), *[np.eye(k)[v] for k, v in zip(SHAPE, items, strict=True)]]
    for i, j in ((0, 5), (0, 1), (5, 1)):
        blocks.append(np.eye(SHAPE[i] * SHAPE[j])[items[i] * SHAPE[j] + items[j]])
    return np.column_stack(blocks)


def softmax(x):
    p = np.exp(x - x.max(axis=1, keepdims=True))
    return p / p.sum(axis=1, keepdims=True)


def fit(groups, arm, seed):
    rng = np.random.default_rng(seed)
    x = design(arm)
    w = np.zeros((x.shape[1], 3))
    losses = []
    for step in range(1, UPDATES + 1):
        # Each family draws a group of rows. Each domain and replica is equally likely within it.
        chunks = []
        count = rng.multinomial(BATCH, np.full(len(groups), 1 / len(groups)))
        for g, n in zip(groups, count, strict=True):
            size = rng.multinomial(n, np.full(len(g), 1 / len(g)))
            for a, b in zip(g, size, strict=True):
                chunks.append(a[rng.integers(2, size=b), rng.integers(a.shape[1], size=b)])
        features, target = np.concatenate(chunks).T
        mat = x[features]
        p = softmax(mat @ w)
        if step in (1, 8, 16, 32, 64, 96, 128):
            losses.append((step, -np.log(p[np.arange(BATCH), target]).mean()))
        p[np.arange(BATCH), target] -= 1
        w -= 0.35 * (mat.T @ p / BATCH + 0.001 * w)
    return w, softmax(x @ w), losses


def freeze(out):
    t, c = perf_counter(), process_time()
    out.mkdir(parents=True, exist_ok=False)
    source_hash = inputs()
    domains, ledger = load()
    write_csv(out / "sources.csv", ledger)
    parts = folds(domains)
    tables, weights, jobs, paths, curves = {}, {}, {}, [], []
    for fold, part in parts.items():
        for stride in (1, 2):
            training_only = list(runs(part["train"], stride))
            if {x[0] for x in training_only} != set(part["train"]):
                raise ValueError("training set mismatch")
            for seed in SEEDS:
                for arm in ARMS:
                    tag = key(fold, stride, arm, seed)
                    wall, cpu = perf_counter(), process_time()
                    groups, audit = training(training_only, arm, seed, domains)
                    weights[tag], tables[tag], losses = fit(groups, arm, seed)
                    costs = [r for r in ledger if r["domain"] in part["train"]]
                    jobs[tag] = dict(
                        job=tag,
                        fold=fold,
                        train="|".join(part["train"]),
                        test="|".join(part["test"]),
                        stride=stride,
                        arm=arm,
                        seed=seed,
                        examples=sum(a["rows"] for a in audit),
                        params=weights[tag].size,
                        updates=UPDATES,
                        batch=BATCH,
                        acquisition_s=sum(r["wall_s"] for r in costs if r["valid_time"]),
                        preparation_s=sum(r["wall_s"] for r in costs if not r["valid_time"]),
                        wall_s=perf_counter() - wall,
                        cpu_s=process_time() - cpu,
                        status="ok",
                    )
                    paths.extend(dict(job=tag, **a) for a in audit)
                    curves.extend(dict(job=tag, step=k, train_nll=v) for k, v in losses)
    write_csv(out / "jobs.csv", list(jobs.values()))
    write_csv(out / "orders.csv", paths)
    write_csv(out / "loss.csv", curves)
    np.savez_compressed(out / "tables.npz", **tables)
    np.savez_compressed(out / "weights.npz", **weights)
    check(ROOT, source_hash)
    dump(
        out / "freeze.json",
        dict(
            inputs=source_hash,
            domains=domains,
            folds=parts,
            files=hashes(out),
            python=platform.python_version(),
            numpy=np.__version__,
            system=platform.platform(),
            frozen=datetime.now().astimezone().isoformat(),
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
        ),
    )


def evaluate(out, dest):
    from .score import report

    frozen = json.loads((out / "freeze.json").read_text())
    check(ROOT, frozen["inputs"])
    check(out, frozen["files"])
    dest.mkdir(exist_ok=False)
    with np.load(out / "tables.npz") as tables:
        report(frozen["folds"], tables, dest)


def run(out):
    freeze(out)
    t, c = perf_counter(), process_time()
    evaluate(out, out / "results")
    dump(
        out / "receipt.json",
        dict(
            freeze=sha(out / "freeze.json"),
            scores=hashes(out / "results"),
            scored=datetime.now().astimezone().isoformat(),
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
        ),
    )


def verify(out):
    proof = json.loads((out / "receipt.json").read_text())
    check(out, {"freeze.json": proof["freeze"]})
    check(out / "results", proof["scores"])
    with TemporaryDirectory() as tmp:
        target = Path(tmp) / "results"
        evaluate(out, target)
        if hashes(target) != proof["scores"]:
            raise ValueError("rescoring mismatch")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["run", "verify"])
    p.add_argument("out", type=Path)
    args = p.parse_args()
    (run if args.action == "run" else verify)(args.out)
