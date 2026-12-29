"""D1 synthetic checks. No protein data or simulation engine required."""

import argparse
import csv
import hashlib
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

SEEDS = (1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063)
ARMS = ("G3-weights", "G3", "G4", "G4-no-entry", "G5-time")
UPDATES = 160
TICKS = 24
# Axes: condition, current state, direction of the most recent entry (CCW, CW).
HAZARD = np.array(
    [[[0.05, 0.10], [0.18, 0.36], [0.32, 0.24]], [[0.24, 0.42], [0.04, 0.09], [0.18, 0.30]]]
)
CW = np.broadcast_to(np.array([[[0.22, 0.78]], [[0.38, 0.62]]]), HAZARD.shape)
F, G = np.array([0.0, 0.9, 0.4]), np.array([0.15, 0.45, 0.95])


def occupancy(h):
    """The embedded six-edge chain is doubly stochastic. Weight by mean dwell."""
    duration = (1 / h).sum(2)
    return duration / duration.sum(1, keepdims=True)


def draw(seed, stream, count):
    """Independent fixed-horizon launches with known incoming orientation."""
    rng = np.random.default_rng([seed, stream])
    paths = np.empty((2, count, TICKS + 1), dtype=int)
    c = np.arange(2)[:, None]
    i = paths[:, :, 0] = rng.integers(3, size=(2, count))
    first = d = rng.integers(2, size=i.shape)
    for t in range(1, TICKS + 1):
        change = rng.random(i.shape) < HAZARD[c, i, d]
        turn = rng.random(i.shape) < CW[c, i, d]
        d = np.where(change, turn, d)
        i = paths[:, :, t] = (i + change * (2 * d - 1)) % 3
    return paths, first


def shuffle(paths, seed):
    out = paths.copy()
    out[..., 1:] = np.random.default_rng([seed, 2]).permuted(paths[..., 1:], axis=-1)
    np.testing.assert_array_equal(np.sort(out, axis=-1), np.sort(paths, axis=-1))
    return out


def counts(paths, first):
    """Exposure, observed exits and clockwise exits by edge, including final survival."""
    if paths.shape[:2] != first.shape or paths.shape[0] != 2:
        raise ValueError("Invalid entry metadata")
    c, d = np.arange(2)[:, None], first
    total = np.zeros((3, 12), dtype=int)
    for t in range(paths.shape[2] - 1):
        i, j = paths[:, :, t], paths[:, :, t + 1]
        edge = 6 * c + 2 * i + d
        turn = (j - i) % 3 == 1
        for row, keys in zip(total, (edge.ravel(), edge[i != j], edge[turn]), strict=True):
            row += np.bincount(keys, minlength=12)
        d = np.where(i != j, turn, d)
    return total.reshape(3, 2, 3, 2)


def fit(arm, labels, measured, stats, seed):
    """Independent fixed-step fits. Mask disabled heads rather than reporting defaults."""
    if arm not in ARMS:
        raise ValueError("Unknown experiment arm")
    rng = np.random.default_rng([seed, 3])
    logits = rng.normal(0, 0.03, (2, 3))
    clock = rng.normal(0, 0.03, (2, 2, 3, 2))
    timed = arm in ("G4", "G4-no-entry", "G5-time")
    if timed:
        if arm == "G4-no-entry":
            stats = stats.sum(-1, keepdims=True)
            clock[:] = clock.mean(-1, keepdims=True)
        exposure, exits, cw = stats
        # Diagonal preconditioner for joint censored event log likelihood.
        target = np.stack([exits, cw])
        weight = np.stack([exposure, exits])

    def softmax(x):
        e = np.exp(x - x.max(1, keepdims=True))
        return e / e.sum(1, keepdims=True)

    for _ in range(UPDATES):
        p = softmax(logits)
        grad = p - labels
        if arm != "G3-weights":
            obs = (p @ F)[:, None]
            grad += 4 * (obs - measured[:, None]) * p * (F - obs)
        logits -= 0.8 * grad
        if timed:
            prob = 1 / (1 + np.exp(-clock))
            clock -= (weight * prob - target) / np.maximum(weight, 1)
    return dict(
        arm=arm,
        seed=seed,
        population=softmax(logits).tolist(),
        clock=(1 / (1 + np.exp(-clock))).tolist() if timed else None,
    )


def score(pred, held, measured):
    p = np.asarray(pred["population"])
    truth = occupancy(HAZARD)
    diff = p - truth
    row = dict(
        seed=pred["seed"],
        arm=pred["arm"],
        state_tv=abs(diff).sum(1).mean() / 2,
        rare_mae=abs(diff[np.arange(2), truth.argmin(1)]).mean(),
        response_error=abs(diff[1] - diff[0]).sum() / 2,
        held_forward_mae=abs(p @ G - measured).mean(),
        nll_tick=None,
        exit_tv=None,
        survival_mae=None,
        log_dwell_mae=None,
    )
    if pred["clock"] is not None:
        h, q = np.asarray(pred["clock"])
        n, k, w = held
        ll = k * np.log(h) + (n - k) * np.log1p(-h) + w * np.log(q) + (k - w) * np.log1p(-q)
        lag = np.array([1, 4, 16])[:, None, None, None]
        row.update(
            nll_tick=-ll.sum() / n.sum(),
            exit_tv=abs(q - CW).mean(),
            survival_mae=abs((1 - h) ** lag - (1 - HAZARD) ** lag).mean(),
            log_dwell_mae=abs(np.log(h / HAZARD)).mean(),
        )
    return row


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, rows):
    with path.open("x", newline="") as f:
        table = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def freeze(out, costs):
    models, inputs = [], []
    for seed in SEEDS:
        start = time.perf_counter(), time.process_time()
        rng = np.random.default_rng([seed, 0])
        pop = occupancy(HAZARD)
        labels = np.stack([rng.multinomial(128, p) for p in pop]) / 128
        observed = rng.binomial(256, pop @ F) / 256
        paths, entry = draw(seed, 1, 128)
        by_order = {}
        for name, x in (("ordered", paths), ("shuffled", shuffle(paths, seed))):
            data = counts(x, entry)
            inputs.append(
                dict(
                    seed=seed,
                    variant=name,
                    ticks=data[0].sum(),
                    exits=data[1].sum(),
                    paths_without_exit=(np.diff(x) == 0).all(-1).sum(),
                    labels=labels.tolist(),
                    observed=observed.tolist(),
                    sha256=hashlib.sha256(x.tobytes() + entry.tobytes()).hexdigest(),
                )
            )
            by_order[name] = data
        costs.append(cost(seed, "prepare", start))
        for arm in ARMS:
            start = time.perf_counter(), time.process_time()
            stats = by_order["shuffled" if arm == "G5-time" else "ordered"]
            models.append(fit(arm, labels, observed, stats, seed))
            costs.append(cost(seed, arm, start))
    write(out / "inputs.csv", inputs)
    frozen = out / "predictions.json"
    frozen.write_text(json.dumps(models, allow_nan=False) + "\n")
    manifest = dict(
        python=sys.version,
        numpy=np.__version__,
        machine=platform.machine(),
        code=digest(Path(__file__)),
        predictions=digest(frozen),
        inputs=digest(out / "inputs.csv"),
        updates=UPDATES,
        seeds=SEEDS,
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def evaluate(out, costs):
    frozen = out / "predictions.json"
    manifest = json.loads((out / "manifest.json").read_text())
    if (
        digest(frozen) != manifest["predictions"]
        or digest(Path(__file__)) != manifest["code"]
        or digest(out / "inputs.csv") != manifest["inputs"]
    ):
        raise ValueError("Archive mismatch")
    models = json.loads(frozen.read_text())
    if [(m["seed"], m["arm"]) for m in models] != [(s, a) for s in SEEDS for a in ARMS]:
        raise ValueError("Incomplete pairs")
    rows = []
    for seed in SEEDS:
        start = time.perf_counter(), time.process_time()
        held = counts(*draw(seed, 4, 512))
        obs = np.random.default_rng([seed, 5]).binomial(8192, occupancy(HAZARD) @ G) / 8192
        rows.extend(score(m, held, obs) for m in models if m["seed"] == seed)
        costs.append(cost(seed, "heldout", start))
    return rows


def cost(seed, stage, start):
    return dict(
        seed=seed,
        stage=stage,
        wall_s=time.perf_counter() - start[0],
        cpu_s=time.process_time() - start[1],
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["run", "verify"])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    costs, out = [], args.directory
    if args.mode == "run":
        out.mkdir(parents=True, exist_ok=False)
        freeze(out, costs)
        rows = evaluate(out, costs)
        write(out / "scores.csv", rows)
        write(out / "costs.csv", costs)
    else:
        rows = evaluate(out, costs)
        with (out / "scores.csv").open() as f:
            for want, got in zip(csv.DictReader(f), rows, strict=True):
                if want["arm"] != got["arm"] or int(want["seed"]) != got["seed"]:
                    raise ValueError("Missing paired row")
                for key, value in got.items():
                    if key == "arm" or (value is None and not want[key]):
                        continue
                    np.testing.assert_allclose(value, float(want[key]), rtol=1e-11, atol=1e-12)
    print(len(rows), "paired seed/arm rows", args.mode)


if __name__ == "__main__":
    main()
