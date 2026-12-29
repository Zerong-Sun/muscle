"""Temperature-held-out apparent two-state probabilities for one exact Yfh1 protocol."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = HERE / "runs" / "2026-12-29-D1-X01"
PROTOCOL = dict(
    system="S. cerevisiae Yfh1",
    assay="15N HSQC, Table 1",
    pressure_bar=1,
    buffer="HEPES",
    buffer_mM=20,
    pH=7,
    protein_mM=0.5,
    DTT_mM=2,
    D2O_percent=5,
    added_salt=False,
)
TEMPS = (283, 288, 293, 298, 303)
SEEDS = (17, 29, 43, 59, 73, 89, 97, 101)
ARMS = ("weights", "joint", "wrong_temperature")
STEPS = 128
R = 8.31446261815324 / 4184  # kcal/mol/K
SOURCE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12042054/#tbl1"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def design(t):
    x = (np.asarray(t) - 293.0) / 10
    return np.stack([np.ones_like(x), x, x**2], axis=-1)


def sigmoid(z):
    return 1 / (1 + np.exp(-z))


def fit(train_k, dg, peak, seed, arm):
    """Fold-local training. Only a separate 1D methyl resonance may constrain 2D labels."""
    if (
        arm not in ARMS
        or train_k.shape != (4,)
        or len(set(train_k)) != 4
        or not set(train_k) < set(TEMPS)
        or dg.shape != (4,)
        or peak.shape != (4,)
        or (peak <= 0).any()
        or not np.isfinite([dg, peak]).all()
    ):
        raise ValueError("Unexpected fold")
    x = design(train_k)
    label = sigmoid(dg / (R * train_k))
    y = peak / peak.mean()
    if arm == "wrong_temperature":
        y = np.roll(y, 1)
    beta = np.random.default_rng(seed).normal(0, 0.1, 3)
    for _ in range(STEPS):
        p = sigmoid(x @ beta)
        delta = p - label
        shape = p / p.mean()
        e = shape - y
        grad = (e - (e * shape).mean()) * p * (1 - p) / p.mean()
        beta -= 0.4 * (x.T @ (delta + (arm != "weights") * grad)) / len(x)
    return beta


def predict(temperature_K, protocol):
    """Reproduce a held-temperature fold. No generic equilibrium or sequence claims."""
    result = dict(
        status="abstain",
        folded=None,
        unfolded=None,
        valid_population=False,
        valid_time=False,
        source=SOURCE,
        scope="Yfh1 2D NMR apparent two-state proxy",
    )
    if protocol != PROTOCOL or temperature_K not in TEMPS:
        return result
    manifest = json.loads((RUN / "manifest.json").read_text())
    path = RUN / "weights.csv"
    if (
        digest(path) != manifest["weights"]
        or digest(Path(__file__)) != manifest["model"]
        or PROTOCOL != manifest["protocol"]
    ):
        raise ValueError("Model digest or protocol mismatch")
    rows = [r for r in read(path) if int(r["held_K"]) == temperature_K and r["arm"] == "weights"]
    if tuple(int(r["seed"]) for r in rows) != SEEDS or any(
        temperature_K in json.loads(r["train_K"]) for r in rows
    ):
        raise ValueError("Incomplete fit")
    p = float(
        np.mean([sigmoid(design(temperature_K) @ np.array(json.loads(r["beta"]))) for r in rows])
    )
    return dict(result, status="apparent_only", folded=p, unfolded=1 - p)
