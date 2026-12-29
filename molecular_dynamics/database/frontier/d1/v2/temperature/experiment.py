"""D1-H02: extrapolate contact fractions to two unseen temperatures per domain."""

import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "transfer/external.csv"
TRAIN = (320, 348, 379)
TEST = (413, 450)
SEEDS = (17, 29, 43)
BUDGET = (20, 100, 200)
ARMS = ("conditioned", "constant", "swapped", "last", "static")
METRICS = ("native", "near", "response")
DEFAULT = HERE / "runs/2026-12-29-D1-H02"


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def manifest():
    return {p.name: sha(p) for p in (HERE / "protocol.md", HERE / "experiment.py", SOURCE)}


def records():
    with SOURCE.open() as f:
        return list(csv.DictReader(f))


def dump(p, value):
    with p.open("x") as f:
        print(json.dumps(value, indent=2, allow_nan=False), file=f)


def write(p, rows):
    with p.open("x") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: round(float(v), 8) if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def extract(src, record, temps):
    import h5py

    d = record["domain"]
    path = src / (d + ".h5")
    if path.stat().st_size != int(record["bytes"]) or sha(path) != record["sha256"]:
        raise ValueError("wrong HDF5 source")
    with h5py.File(path) as f:
        g = f[d]
        pdb = g["pdbProteinAtoms"][()].decode()
        lines = [s for s in pdb.splitlines() if s.startswith(("ATOM", "HETATM"))]
        atoms = g["psf"][()].decode().split("!NATOM")[1].splitlines()[1 : len(lines) + 1]
        if not all(a.split()[4] == s[12:16].strip() for a, s in zip(atoms, lines, strict=True)):
            raise ValueError("atom order")
        ca = [k for k, s in enumerate(lines) if s[12:16].strip() == "CA"]
        if (
            len(ca) != int(record["n"])
            or g.attrs["numChains"] != 1
            or len(ca) != g.attrs["numResidues"]
        ):
            raise ValueError("wrong chain")
        a = np.array([[float(lines[k][j : j + 8]) for j in (30, 38, 46)] for k in ca]) / 10
        i, j = np.triu_indices(len(ca), 4)
        dist = np.linalg.norm(a[i] - a[j], axis=-1)
        keep = dist < 0.95
        i, j = i[keep], j[keep]
        bits = []
        for t in temps:
            replicas = []
            for r in range(5):
                x = g[f"{t}/{r}/coords"][:200][:, ca].astype(float) / 10
                if x.shape != (200, len(ca), 3) or not np.isfinite(x).all():
                    raise ValueError("bad trajectory")
                length = np.linalg.norm(np.diff(x, axis=1), axis=-1)
                if length.max() > 0.45 or length.min() < 0.25:
                    raise ValueError("check length units")
                replicas.append(np.linalg.norm(x[:, i] - x[:, j], axis=-1) < 0.8)
            bits.append(replicas)
    return np.column_stack([i, j, dist[keep]]), np.packbits(bits, axis=-1)


def design(temperatures, use):
    t = np.asarray(temperatures)
    return np.column_stack([np.ones(len(t)), (t - 348) / 31 if use else np.zeros(len(t))])


def sigmoid(z):
    return 1 / (1 + np.exp(-z))


def fit(bits, seed, use):
    if bits.shape[:2] != (3, 5) or bits.shape[2] not in BUDGET:
        raise ValueError("training temperatures or budget mismatch")
    rng = np.random.default_rng(seed)
    x = design(TRAIN, use)
    w = np.zeros((2, bits.shape[-1]))
    for _ in range(128):
        frames = rng.integers(bits.shape[2], size=(3, 5, 8))
        y = bits[np.arange(3)[:, None, None], np.arange(5)[None, :, None], frames].mean((1, 2))
        grad = x.T @ (sigmoid(x @ w) - y) / 3
        grad[1] += 0.03 * w[1]
        w -= 0.5 * grad
    return w


def name(d, n, s, arm):
    return f"{d}__{n}__{s}__{arm}"


def train(panel):
    jobs, weights, pred = [], {}, {}
    for r in records():
        d = r["domain"]
        native = panel[d + "_pairs"][:, 2] < 0.8
        bits = np.unpackbits(panel[d], axis=-1, count=len(native))
        for n in BUDGET:
            for seed in SEEDS:
                for arm in ARMS:
                    t, c = perf_counter(), process_time()
                    tag = name(d, n, seed, arm)
                    if arm in ARMS[:2]:
                        w = fit(bits[:, :, :n], seed, arm == "conditioned")
                        weights[tag] = w
                        p = sigmoid(design(TEST, arm == "conditioned") @ w)
                    elif arm == "swapped":
                        p = pred[name(d, n, seed, "conditioned")][::-1].copy()
                    elif arm == "last":
                        p = np.tile(bits[-1, :, :n].mean((0, 1)), (2, 1))
                    else:
                        p = np.tile(native.astype(float), (2, 1))
                    pred[tag] = p
                    jobs.append(
                        dict(
                            domain=d,
                            n=n,
                            arm=arm,
                            seed=seed,
                            training_frames=cost(n, arm),
                            updates=128 if arm in ARMS[:2] else 0,
                            wall_s=perf_counter() - t,
                            cpu_s=process_time() - c,
                            reuse="conditioned" if arm == "swapped" else "",
                        )
                    )
    return jobs, weights, pred


def cost(n, arm):
    return n * (0 if arm == "static" else 5 if arm == "last" else 15)


def boot(pred, y, native, rep, seed):
    # Resample full paths and paired training seeds. Do not treat individual pairs as units.
    m = len(rep)
    mean = y[np.arange(2)[None, :, None], rep].mean(2)
    response = np.abs(np.diff(pred, axis=1).squeeze(1)[None] - np.diff(mean, axis=1)).mean(-1)
    scores = []
    for mask in (native, ~native):
        e = np.abs(pred[:, :, None, mask] - y[None, :, :, mask]).mean(-1)
        sampled = e[:, np.arange(2)[None, :, None], rep].mean((2, 3)).T
        scores.append(sampled[np.arange(m)[:, None], seed].mean(-1))
    scores.append(response[np.arange(m)[:, None], seed].mean(-1))
    return np.column_stack(scores)


def results(out, dest):
    dest.mkdir()
    rng = np.random.default_rng(90210)
    train_panel = np.load(out / "train.npz")
    test = np.load(out / "test.npz")
    preds = np.load(out / "predictions.npz")
    scores, raw, detail, draws = [], {}, [], {}
    seed = rng.integers(3, size=(2000, 3))
    domains = [r["domain"] for r in records()]
    for d in domains:
        native = train_panel[d + "_pairs"][:, 2] < 0.8
        y = np.unpackbits(test[d], axis=-1, count=len(native)).mean(2)
        rep = rng.integers(5, size=(2000, 2, 5))
        for n in BUDGET:
            for arm in ARMS:
                p = np.stack([preds[name(d, n, s, arm)] for s in SEEDS])
                errors = abs(p[:, :, None] - y[None])
                change = np.abs((p[:, 1] - p[:, 0]) - (y[1].mean(0) - y[0].mean(0))).mean(-1)
                vals = np.column_stack(
                    [
                        errors[..., native].mean((1, 2, 3)),
                        errors[..., ~native].mean((1, 2, 3)),
                        change,
                    ]
                )
                raw[d, n, arm] = vals.mean(0)
                if n == 200 and arm in ARMS[:2]:
                    draws[d, arm] = boot(p, y, native, rep, seed)
                for k, s in enumerate(SEEDS):
                    scores.append(
                        dict(
                            domain=d,
                            n=n,
                            arm=arm,
                            seed=s,
                            **dict(zip(METRICS, vals[k], strict=True)),
                        )
                    )
                    for j, t in enumerate(TEST):
                        for r in range(5):
                            e = errors[k, j, r]
                            detail.append(
                                dict(
                                    domain=d,
                                    n=n,
                                    arm=arm,
                                    seed=s,
                                    temperature_K=t,
                                    replica=r,
                                    native=e[native].mean(),
                                    near=e[~native].mean(),
                                )
                            )
    summary = []
    for n in BUDGET:
        for arm in ARMS:
            avg = np.mean([raw[d, n, arm] for d in domains], 0)
            baseline = np.mean([raw[d, n, "static"] for d in domains], 0)
            summary.append(
                dict(
                    n=n,
                    arm=arm,
                    frames_per_domain=cost(n, arm),
                    **dict(zip(METRICS, avg, strict=True)),
                    **{
                        "gain_per_1000_" + m: (b - a) * 1000 / cost(n, arm) if cost(n, arm) else ""
                        for m, a, b in zip(METRICS, avg, baseline, strict=True)
                    },
                )
            )
    paired = []
    idx = rng.integers(len(domains), size=(2000, len(domains)))
    for d in [*domains, "ALL"]:
        delta = np.array([raw[v, 200, "conditioned"] - raw[v, 200, "constant"] for v in domains])
        dist = np.stack([draws[v, "conditioned"] - draws[v, "constant"] for v in domains], axis=1)
        point = delta.mean(0) if d == "ALL" else delta[domains.index(d)]
        z = (
            dist[np.arange(len(idx))[:, None], idx].mean(1)
            if d == "ALL"
            else dist[:, domains.index(d)]
        )
        upper = np.quantile(z, 1 - 0.05 / 3, axis=0)
        for k, m in enumerate(METRICS):
            lo, hi = np.quantile(z[:, k], [0.025, 0.975])
            paired.append(
                dict(
                    domain=d,
                    metric=m,
                    delta=point[k],
                    lo95=lo,
                    hi95=hi,
                    upper95_simultaneous=upper[k],
                    joint_pass=int((upper < 0).all()),
                    regression=int(point[k] > 0),
                )
            )
    for file, rows in (
        ("scores", scores),
        ("replicas", detail),
        ("paired", paired),
        ("summary", summary),
    ):
        write(dest / (file + ".csv"), rows)
    for f in train_panel, test, preds:
        f.close()


def hashes(path):
    return {p.name: sha(p) for p in sorted(path.iterdir()) if p.is_file()}


def run(out, src):
    import h5py

    t, c = perf_counter(), process_time()
    inputs = manifest()
    out.mkdir(exist_ok=False, parents=True)
    panel = {}
    for r in records():
        d = r["domain"]
        panel[d + "_pairs"], panel[d] = extract(src, r, TRAIN)
    np.savez_compressed(out / "train.npz", **panel)
    jobs, weights, pred = train(panel)
    write(out / "jobs.csv", jobs)
    np.savez_compressed(out / "weights.npz", **weights)
    np.savez_compressed(out / "predictions.npz", **pred)
    dump(
        out / "freeze.json",
        dict(
            inputs=inputs,
            files=hashes(out),
            train=TRAIN,
            test=TEST,
            frozen=datetime.now().astimezone().isoformat(),
            python=platform.python_version(),
            numpy=np.__version__,
            h5py=h5py.__version__,
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
        ),
    )
    test = {}
    for r in records():
        d = r["domain"]
        pairs, test[d] = extract(src, r, TEST)
        np.testing.assert_array_equal(pairs, panel[d + "_pairs"])
    np.savez_compressed(out / "test.npz", **test)
    results(out, out / "results")
    dump(
        out / "receipt.json",
        dict(
            freeze=sha(out / "freeze.json"),
            test=sha(out / "test.npz"),
            scores=hashes(out / "results"),
            completed=datetime.now().astimezone().isoformat(),
            total_wall_s=perf_counter() - t,
            total_cpu_s=process_time() - c,
        ),
    )


def verify(out):
    receipt = json.loads((out / "receipt.json").read_text())
    frozen = json.loads((out / "freeze.json").read_text())
    if frozen["inputs"] != manifest():
        raise ValueError("input drift")
    for file, expected in {
        **frozen["files"],
        "freeze.json": receipt["freeze"],
        "test.npz": receipt["test"],
    }.items():
        if sha(out / file) != expected:
            raise ValueError(file)
    if receipt["scores"] != hashes(out / "results"):
        raise ValueError("result drift")
    with TemporaryDirectory() as tmp:
        dest = Path(tmp) / "results"
        results(out, dest)
        if hashes(dest) != receipt["scores"]:
            raise ValueError("replay drift")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["run", "verify"])
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path)
    args = p.parse_args()
    if args.action == "run":
        run(args.out, args.cache)
    else:
        verify(args.out)
