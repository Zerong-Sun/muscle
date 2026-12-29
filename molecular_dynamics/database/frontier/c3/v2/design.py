"""Public inputs for C3 v2. No reference parameters, labels, or test seeds."""

import itertools
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "results/2026-12-29/c3-002"
VERSION = "c3.2"
UNIT = "synthetic_time"
REPS, TRAIN, EXTRA, TEST, SIM = 24, 1536, 128, 2048, 2048
LAGS = (1, 2, 4, 8, 16)
TIMES = (0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24)
EARLY = 2.0  # observation horizon, also used for the old fixed comparator
ARMS = ("learned", "fixed", "oracle")
GRID = np.arange(10, 991, dtype=float) / 100
MIN_EVENTS = 20
BOOT = 5000
LIMITS = dict(
    exit_tv=0.060,
    history_gap=0.100,
    survival=0.080,
    tail=0.050,
    joint=0.060,
    corr=0.120,
    lag_tv=0.080,
    mfpt_log=0.160,
    compose_tv=0.070,
    ck_tv=0.070,
    coverage_error=0.035,
    cif=0.060,
    survival_sup=0.080,
)


def contexts(n):
    return [
        (s, p, d, w)
        for s, p, d, w in itertools.product(range(n), range(n), (-1, 1), (0, 1))
        if s != p
    ]
