"""Frozen finite-chain benchmark and single-threaded weighted ensemble implementation."""

import ctypes as ct
import hashlib
import json
import os
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED, REPEATS, N, S, BLOCK, BURN, LENGTH = 2026123002, 64, 96, 18, 4, 4096, 8192
NAMES = ("direct", "uniform", "geometry", "committor", "time", "cells", "oracle", "pilot")
HEIGHTS = (0, 6)
TRIALS = 256
WALK = N * (BURN + LENGTH)
STAMP = "2026-12-30/C2-001"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matches(path, expected):
    """Preserve exact source provenance across post-run formatting changes."""
    actual = digest(path)
    if actual == expected:
        return True
    record = HERE / "source_records"
    name = str(path.resolve().relative_to(HERE))
    approved = json.loads((record / "versions.json").read_text()).get(name)
    return bool(
        approved
        and approved["release"] == actual
        and approved["run"] == expected
        and digest(record / (name + ".txt")) == expected
    )


def check_plan():
    if digest(HERE / "PROTOCOL.md") != (HERE / "PROTOCOL.sha256").read_text().split()[0]:
        raise ValueError("Protocol changed")


def rng(h, arm, rep, purpose):
    return np.random.Generator(np.random.Philox([SEED, h, arm, rep, purpose]))


@contextmanager
def compiled():
    root = str(HERE)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        lib = str(Path(tmp) / "walk.so")
        args = [
            "cc",
            "-std=c99",
            "-Wall",
            "-Werror",
            "-fPIC",
            "-shared",
            "-O3",
            "-ffp-contract=off",
            "-o",
            lib,
            str(HERE / "walk.c"),
            "-lm",
        ]
        subprocess.run(args, check=True, env={**os.environ, "TMPDIR": tmp})
        dll = ct.CDLL(lib)
        f = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        b = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
        dll.walk.argtypes = [ct.c_int] * 4 + [f, f, b, f, f, f, f, f, f, f, f, b, f]
        dll.walk.restype = ct.c_int
        dll.probe.argtypes = [f, f, f]
        dll.probe.restype = ct.c_int
        yield dll


def model(height):
    """Same potential, reflecting endpoints and source weights as C4 for H=0."""
    x = np.linspace(-1.5, 1.5, 25)
    v = (1.25 + (height / 2) * ((x > 0) & (x < 1))) * (1 - np.cos(2 * np.pi * x)) + 0.4 * x
    d = np.diff(v) / 2
    generator = (np.diag(np.exp(-d), 1) + np.diag(np.exp(d), -1)) * 64
    generator[[0, -1]] *= 2
    np.fill_diagonal(generator, -generator.sum(1))
    dt = 0.9 / max(-np.diag(generator))
    p = np.eye(len(x)) + dt * generator
    alpha = np.exp(-v[:S])
    alpha[7:] = 0
    alpha[[0, 6]] *= 0.5
    alpha /= alpha.sum()
    q = p[:S, :S].copy()
    b = p[:S, S].copy()
    a = np.diag(p, -1)[: S - 1]
    thresholds = np.column_stack([np.r_[0.0, a], 1 - np.diag(p, 1)[:S]])
    return q, b, alpha, dt, thresholds


def solve(q, b, a):
    """Independent first-hit and source-sink stationary equations, in ticks."""
    k = q + np.outer(b, a)
    m = np.linalg.solve(np.eye(S) - q, np.ones(S))
    eta = np.linalg.solve(np.eye(S) - k.T + np.ones((S, S)), np.ones(S))
    j = float(eta @ b)
    if abs((a @ m) * j - 1) > 1e-9 or min(m) <= 0 or min(eta) < 0:
        raise ArithmeticError("inconsistent source-sink solution")
    return k, m, eta, j


def truth(h):
    q, b, a, dt, _ = model(h)
    k, m, eta, j = solve(q, b, a)

    def relative(t):
        return float(a @ np.linalg.matrix_power(k, t) @ b / j - 1)

    return dict(
        height=h,
        dt=dt,
        mfpt_ticks=float(a @ m),
        mfpt=float(a @ m) * dt,
        flux=j / dt,
        stationary_error=float(np.max(np.abs(eta @ k - eta))),
        identity_error=abs((a @ m) * j - 1),
        burn_error=relative(BURN),
        pilot_burn_error=relative(BURN - 48),
        startup_error=relative(0),
    )


def priorities(q, b, a):
    """Compute squared martingale increments with centered sums to avoid cancellation."""
    m = np.linalg.solve(np.eye(S) - q, np.ones(S))
    if not np.all(np.isfinite(m)) or min(m) <= 0:
        raise ArithmeticError("invalid stopping times")
    # E[T_ticks*hit - m(next) | x] = 1 - m(x).
    shift = m[:, None] - 1 - m[None, :]
    var = (q * shift**2).sum(1) + b * ((a @ m + shift) ** 2 @ a)
    k = q + np.outer(b, a)
    acc = var.copy()
    for _ in range(BLOCK - 1):
        acc = var + k @ acc
    return np.sqrt(acc)


def policy(model_data, h, arm, rep):
    q, b, a, dt, thresholds = model_data
    method = NAMES[arm]
    weights = np.full(S, -1.0)
    warm = BURN
    fallback = False
    bins = np.arange(S)
    if method == "uniform":
        bins = bins // 8
    elif method == "geometry":
        bins = bins // 3
    elif method == "committor":
        prob = np.zeros(S)
        prob[7:] = np.linalg.solve(np.eye(S - 7) - q[7:, 7:], b[7:])
        bins = np.where(
            prob == 0, 0, 1 + np.searchsorted([0.01, 0.1, 0.5, 0.9], prob, side="right")
        )
    elif method == "time":
        x = np.log(np.linalg.solve(np.eye(S) - q, np.ones(S)))
        bins = np.searchsorted(np.linspace(x.min(), x.max(), 7)[1:-1], x, side="right")
    elif method in ("oracle", "pilot"):
        if method == "pilot":
            warm -= TRIALS * S // N
            u = rng(h, arm, rep, 4).random((S, TRIALS))
            moves = (u >= thresholds[:, 1, None]).astype(int) - (u < thresholds[:, 0, None]).astype(
                int
            )
            end = np.arange(S)[:, None] + moves
            counts = np.array([np.bincount(row, minlength=S + 1) for row in end])
            q, b = counts[:, :S] / TRIALS, counts[:, S] / TRIALS
        try:
            if not b[-1] or np.any(np.diag(q, 1) == 0):
                raise ArithmeticError("pilot lost support")
            weights = priorities(q, b, a)
        except (np.linalg.LinAlgError, ArithmeticError):
            if method != "pilot":
                raise
            fallback = True
    return np.asarray(bins, np.uint8), weights, warm, fallback


def sample(dll, data, h, arm, rep, trace=0, reinject=None):
    """One complete ensemble is the independent unit. No early stopping."""
    bins, priority, warm, fallback = policy(data, h, arm, rep)
    q, b, a, dt, trans = data
    total = (warm + LENGTH) // BLOCK
    inj = a if reinject is None else reinject
    if not np.array_equal(inj, a):
        raise ValueError("reinjection mismatch")
    cdf = np.cumsum(inj)
    init = rng(h, arm, rep, 0).random(N)
    motion = rng(h, arm, rep, 1).random((total, BLOCK, N))
    recycle = rng(h, arm, rep, 2).random((total, N))
    offsets = rng(h, arm, rep, 3).random((total, S)) if arm else np.empty(0)
    flux = np.zeros(total)
    roots = np.zeros(N)
    audit = np.zeros(N + 4)
    records = np.empty((total if trace else 0, N, 6), np.uint8)
    weights = np.empty((total if trace else 0, N, 2))
    code = dll.walk(
        int(arm == 0),
        warm // BLOCK,
        total,
        trace,
        trans,
        cdf,
        bins,
        priority,
        init,
        motion,
        recycle,
        offsets,
        flux,
        roots,
        audit,
        records,
        weights,
    )
    if code or not np.all(np.isfinite(audit)) or np.any(roots < 0):
        raise ArithmeticError("resampling audit failed", code)
    f = flux[warm // BLOCK :]
    if abs(roots.sum() - f.sum()) > 1e-10 or abs(audit[4:].sum() - 1) > 1e-10:
        raise ArithmeticError("ancestor ledger failed")
    meta = dict(
        height=h,
        method=NAMES[arm],
        rep=rep,
        warm=warm,
        trial_ticks=(BURN - warm) * N,
        steps=total * BLOCK * N,
        blocks=total,
        stream=f"{SEED}/{h}/{arm}/{rep}",
        fallback=int(fallback),
        mass_error=audit[2],
        bin_error=audit[1],
        expected_error=audit[0],
        observed_drift=audit[3] / total,
        final_roots=int((audit[4:] > 0).sum()),
        end_ess=1 / (audit[4:] @ audit[4:]),
        origin_ess=roots.sum() ** 2 / (roots @ roots) if roots.sum() else 0.0,
        weight=f.sum(),
        flux=f.sum() / (LENGTH * dt),
        early=f[: len(f) // 2].sum() * 2 / (LENGTH * dt),
        late=f[len(f) // 2 :].sum() * 2 / (LENGTH * dt),
    )
    return meta, flux, roots, bins, priority, records, weights
