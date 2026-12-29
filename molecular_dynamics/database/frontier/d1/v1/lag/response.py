"""D1 short-lag regression. Select plain branches only, never load reference arrays."""

import argparse
import csv
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

from molecular_dynamics.database.frontier.a2.v1 import sources

HERE = Path(__file__).resolve().parent
CLASS = HERE.parent / "classification.csv"
ALLOCATION = sources.INT / "allocation.csv"
ARCHIVE = sources.INT / "conformations.npz"
SEEDS = {22001: "plain", 22002: "plain_b"}
ARMS = ("last", "ordered", "shuffled_17", "shuffled_29", "shuffled_43")
STEPS = [72, 104, 136, 168, 200]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="") as f:
        table = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def check(r):
    expected = dict(
        kind="segment",
        continuous=True,
        valid_structure=True,
        valid_time=True,
        valid_population=False,
        valid_force=False,
        bias="unbiased",
        temperature_K=320,
        solvent="OBC2",
        force_field="ff14SB",
        integrator="LangevinMiddle",
        coordinate_unit="nm",
        frames=5,
        frame_steps=STEPS,
        timestep_ps=0.002,
        save_interval_ps=0.064,
        rejection_reason=None,
    )
    if any(r[k] != v for k, v in expected.items()):
        raise ValueError("Ineligible time segment")


def inputs():
    labels = {r["root_id"]: r for r in read(CLASS) if r["topology"]}
    groups = {d: r["topology"] for d, r in labels.items()}
    if len(groups) != 5 or len(set(groups.values())) != 4 or groups["1kwgA03"] != groups["1gcyA02"]:
        raise ValueError("Review holdout groups")
    data, log = {}, []
    with np.load(ARCHIVE) as z:
        for row in read(ALLOCATION):
            d, op, seed = row["domain"], row["op"], int(row["seed"])
            if d not in groups or op not in SEEDS.values():
                continue
            branch = int(row["state"]) - 1
            rid = f"internal/{d}/{op}"
            key = f"{d}_{op}_xyz"
            steps = np.linspace(int(row["pilot_steps"]), int(row["steps"]), 6, dtype=int)[
                1:
            ].tolist()
            ident = sources._identity(d)
            if (
                SEEDS[seed] != op
                or ident["sequence_hash"] != labels[d]["sequence_sha256"]
                or row["proposal"]
                or not 0 <= branch < 4
                or (d, seed, branch) in data
            ):
                raise ValueError("Unexpected parent, sequence or branch")
            base = sources._local(ident, "internal", op, rid, sources.INT / "runs.json.gz", seed)
            x = z[key][5 * branch : 5 * branch + 5]
            # The same A2 constructor and geometry/clock masks, on an allowlisted slice.
            r = sources._coordinates(
                base,
                "segment",
                f"{rid}/{branch}/md",
                ARCHIVE,
                key,
                5 * branch,
                x,
                steps,
                velocity_seed=seed * 10 + branch + 1,
            )
            check(r)
            data[d, seed, branch] = x
            log.append(
                dict(
                    record=r["record_id"],
                    topology=groups[d],
                    seed=seed,
                    key=key,
                    offset=r["offset"],
                    step_indices=steps,
                    interval_ps=r["save_interval_ps"],
                    valid_structure=r["valid_structure"],
                    valid_time=r["valid_time"],
                    velocity_seed=r["velocity_seed"],
                    sha256=hashlib.sha256(x.tobytes()).hexdigest(),
                )
            )
    if len(log) != 40:
        raise ValueError("Incomplete plain runs")
    return groups, data, log


def align(x):
    """Each frame is mapped to frame 1, with no information from later frames."""
    y = x - x.mean(1, keepdims=True)
    u, _, v = np.linalg.svd(y.transpose(0, 2, 1) @ y[0])
    u[:, :, -1] *= np.sign(np.linalg.det(u @ v))[:, None]
    return y @ (u @ v)


def training(groups, data, held, test_seed):
    return {k: align(x) for k, x in data.items() if groups[k[0]] != held and k[1] != test_seed}


def fit(train, groups, arm, lag):
    """Closed-form least squares with equal total loss weight per topology."""
    if arm == "last":
        return 0.0
    terms = {}
    for (d, seed, branch), x in train.items():
        if arm.startswith("shuffled"):
            rng = np.random.default_rng([int(arm.split("_")[1]), seed, branch, *d.encode()])
            x = x[rng.permutation(5)]
        previous = x[1:-lag] - x[: -lag - 1]
        future = x[1 + lag :] - x[1:-lag]
        terms.setdefault(groups[d], []).append([(previous * future).mean(), (previous**2).mean()])
    xy, xx = np.mean([np.mean(t, axis=0) for t in terms.values()], axis=0)
    return float(xy / xx)


def predict(prefix, coefficient):
    if prefix.shape[0] != 3:
        raise ValueError("Exactly three observed frames required")
    aligned = align(prefix)
    return coefficient * (aligned[2] - aligned[1])


def freeze(out):
    groups, data, log = inputs()
    write(out / "segments.csv", log)
    pred, fits = {}, []
    for held in sorted(set(groups.values())):
        for seed in SEEDS:
            train = training(groups, data, held, seed)
            for lag in (1, 2):
                for arm in ARMS:
                    start, cpu = time.perf_counter(), time.process_time()
                    beta = fit(train, groups, arm, lag)
                    for (d, s, b), x in data.items():
                        if groups[d] == held and s == seed:
                            pred[f"{d}_{s}_{b}_{lag}_{arm}"] = predict(x[:3], beta)
                    fits.append(
                        dict(
                            held=held,
                            seed=seed,
                            train_seed=next(iter(train))[1],
                            segments=len(train),
                            lag=lag,
                            arm=arm,
                            beta=beta,
                            wall_s=time.perf_counter() - start,
                            cpu_s=time.process_time() - cpu,
                        )
                    )
    write(out / "fits.csv", fits)
    np.savez_compressed(out / "predictions.npz", **pred)
    meta = dict(
        python=sys.version,
        numpy=np.__version__,
        a2_source=digest(Path(sources.__file__)),
        code=digest(Path(__file__)),
        classification=digest(CLASS),
        allocation=digest(ALLOCATION),
        frozen={f: digest(out / f) for f in ("segments.csv", "fits.csv", "predictions.npz")},
    )
    (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")


def score(out):
    meta = json.loads((out / "manifest.json").read_text())
    if (
        meta["code"] != digest(Path(__file__))
        or meta["classification"] != digest(CLASS)
        or meta["allocation"] != digest(ALLOCATION)
        or any(digest(out / p) != v for p, v in meta["frozen"].items())
    ):
        raise ValueError("Frozen artifact changed")
    groups, data, log = inputs()
    if read(out / "segments.csv") != [{k: str(v) for k, v in r.items()} for r in log]:
        raise ValueError("Segment mismatch")
    rows = []
    with np.load(out / "predictions.npz") as z:
        for d, held in groups.items():
            for seed in SEEDS:
                actual = np.array([align(data[d, seed, b]) for b in range(4)])
                for lag in (1, 2):
                    truth = actual[:, 2 + lag] - actual[:, 2]
                    for arm in ARMS:
                        delta = np.array([z[f"{d}_{seed}_{b}_{lag}_{arm}"] for b in range(4)])
                        if delta.shape != truth.shape or not np.isfinite(delta).all():
                            raise ValueError("Invalid prediction")
                        error = np.sqrt(((delta - truth) ** 2).sum(2).mean(1))
                        rows.append(
                            dict(
                                domain=d,
                                held=held,
                                seed=seed,
                                lag=lag,
                                ps=lag * 0.064,
                                arm=arm,
                                rmse_nm=error.mean(),
                                min_nm=error.min(),
                                max_nm=error.max(),
                            )
                        )
    return rows


def summarize(rows):
    summary = []
    for lag in (1, 2):
        for name in ("last", "ordered", "shuffled"):
            groups = {}
            for r in rows:
                if r["lag"] == lag and r["arm"].split("_")[0] == name:
                    groups.setdefault(r["held"], []).append(r["rmse_nm"])
            totals = {k: np.mean(v) for k, v in sorted(groups.items())}
            summary.append(
                dict(lag=lag, arm=name, mean_nm=np.mean(list(totals.values())), **totals)
            )
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["run", "verify"])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    if args.mode == "run":
        out.mkdir(parents=True, exist_ok=False)
        costs = []
        for stage, fn in (("freeze", freeze), ("score", score)):
            start, cpu = time.perf_counter(), time.process_time()
            rows = fn(out)
            costs.append(
                dict(
                    stage=stage, wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu
                )
            )
        write(out / "scores.csv", rows)
        write(out / "by_group.csv", summarize(rows))
        write(out / "costs.csv", costs)
    else:
        rows = score(out)
        saved = read(out / "scores.csv") + read(out / "by_group.csv")
        for r, w in zip(rows + summarize(rows), saved, strict=True):
            for key, value in r.items():
                if isinstance(value, float):
                    np.testing.assert_allclose(value, float(w[key]), rtol=1e-10, atol=1e-12)
                elif str(value) != w[key]:
                    raise ValueError("Invalid label")
    print(args.mode, len(rows), "short-lag scores")


if __name__ == "__main__":
    main()
