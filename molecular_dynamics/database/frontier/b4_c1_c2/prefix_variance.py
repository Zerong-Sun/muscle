"""Post-hoc diagnostic. Held-out water pairs, independent V2 -> V5 velocity seeds.
This estimates the variance-cost trade-off of a nested control variate, not an observed speed.
"""

import argparse
import csv
import io
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from molecular_dynamics.database.frontier.b4_c1_c2.v1 import study as s  # noqa: E402


def series(v):
    base = HERE / f"v{v}/results/Villin-{v:03d}"
    parts = []
    for b in range(2):
        p = base / f"direct-{b}"
        receipt = json.loads((p / "receipt.json").read_text())
        assert receipt["files"]["frames.npz"] == s.digest(p / "frames.npz")
        with np.load(p / "frames.npz", allow_pickle=False) as f:
            parts.append(f["ca"])
    x = np.concatenate(parts)
    assert x.shape == (48, 2, 4, 10, 35, 3)
    d = s.aligned_rmsd(x, s.anchors()[0][s.ca_index()]).reshape(48, 8, 10)
    return d, (d >= s.BOUNDARY).any(axis=-1).astype(float)


def predict(train, target, test):
    # Train on V2 outside the entire water fold used for V5 evaluation.
    predicted = np.full(test.shape[:2], np.nan)
    for fold in range(4):
        use = np.arange(48) % 4 == fold
        a = train[~use].reshape(-1, train.shape[-1])
        b = test[use].reshape(-1, test.shape[-1])
        y = target[~use].ravel()
        center, scale = a.mean(0), a.std(0)
        a, b = (a - center) / scale, (b - center) / scale
        a, b = np.c_[a, a**2], np.c_[b, b**2]
        a0 = a.mean(0)
        a, b = a - a0, b - a0
        coef = np.linalg.solve(a.T @ a + 10 * np.eye(a.shape[1]), a.T @ (y - y.mean()))
        predicted[use] = (b @ coef + y.mean()).clip(0, 1).reshape(-1, 8)
    assert np.isfinite(predicted).all()
    return predicted


def tradeoff(r, f):
    assert 0 < f < 1 and r >= 0
    if r >= 1 - f:
        return 1.0, 1.0
    multiple = np.sqrt((1 - f) * (1 - r) / (f * r)) if r else np.inf
    factor = (np.sqrt((1 - f) * r) + np.sqrt(f * (1 - r))) ** 2
    return float(multiple), float(1 / factor)


def compute():
    x, y = series(2)
    u, v = series(5)
    assert (y.sum(), v.sum()) == (83, 89)
    paired = v.mean(1)
    estimates = []
    for k in range(1, 10):
        h = predict(x[..., :k], y, u[..., :k])
        # Hits before the truncation can be determined exactly.
        h[(u[..., :k] >= s.BOUNDARY).any(-1)] = 1
        r = np.var(paired - h.mean(1), ddof=1) / np.var(paired, ddof=1)
        multiple, speed = tradeoff(r, k / 10)
        estimates.append(
            dict(
                prefix_fs=k * 20,
                step_fraction=k / 10,
                heldout_brier=np.mean((v - h) ** 2),
                pair_residual_ratio=r,
                ideal_prefixes_per_completion=multiple,
                modeled_ratio=speed,
            )
        )
    return estimates


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    res = compute()
    stream = io.StringIO()
    writer = csv.DictWriter(stream, list(res[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(res)
    file = HERE / "prefix_variance.csv"
    if parser.parse_args().check:
        np.testing.assert_allclose(
            np.loadtxt(file, delimiter=",", skiprows=1),
            [list(row.values()) for row in res],
            rtol=1e-10,
            atol=1e-12,
        )
        for r in (0.001, 0.05, 0.6, 1.0, 2.0):
            for f in (0.1, 0.5, 0.9):
                m, g = tradeoff(r, f)
                assert m >= 1 and np.isclose(1 / g, (1 + (m - 1) * f) * (r + (1 - r) / m))
                grid = np.geomspace(1, 1000, 1000)
                assert np.all((1 + (grid - 1) * f) * (r + (1 - r) / grid) >= 1 / g - 1e-12)
    else:
        with file.open("x") as dest:
            dest.write(stream.getvalue())
    print(stream.getvalue())
