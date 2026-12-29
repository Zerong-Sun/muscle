"""Inputs for the continuous-time C3 experiment. No reference laws."""

from itertools import product

import numpy as np

VERSION = "c3.1"
UNIT = "synthetic_time"
SYSTEMS = {"double": 2, "triple": 3, "memory": 3}
MODELS = ("ctmc", "semi", "history")
ARMS = MODELS + ("fast",)
CUT = 2.0
LAGS = (1, 2, 4, 8, 16)
CURVE = (0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24)
SEED = 2026122903
REPEATS = 24
N_TRAIN, N_UNKNOWN, N_TEST, N_SIM = 1536, 128, 2048, 2048
BOOT = 5000
# Errors of one independent fit vs a hidden repeat. Max over all entrances
# (and evaluation times where relevant), then average over paired repeats.
LIMITS = {
    "exit_tv": 0.060,
    "history_gap": 0.100,
    "survival": 0.080,
    "tail": 0.050,
    "joint": 0.060,
    "corr": 0.120,
    "lag_tv": 0.080,
    "mfpt_log": 0.160,
    "compose_tv": 0.070,
    "ck_tv": 0.070,
    "coverage_error": 0.035,
}
EXIT_KEYS = ("exit_tv", "history_gap")


def contexts(n):
    return [(i, p, d, w) for i, p, d, w in product(range(n), range(n), (-1, 1), (0, 1)) if i != p]


def rng(case, run, stage, model=0):
    # Separate streams even when one arm exits early. Stage 0 is development,
    # 1 training, 2-3 prediction, 4 holdout, 5 bootstrap, 6 temporal permutation.
    return np.random.default_rng([SEED, list(SYSTEMS).index(case), run, stage, model])


def tv(p, q):
    return 0.5 * np.abs(p - q).sum(-1)


def losses(pred, ref):
    """Worst entrance, including the worst error on any within-state contrast."""
    p, q = pred["exit"], ref["exit"]
    c, n = p.shape
    contrast = (p - q).reshape(n, c // n, n)
    surv = np.abs(pred["survival"] - ref["survival"])
    positive = ref["hit"] > 0
    lag = pred["lag"]
    split = pred["split"] if "split" in pred else ref["lag"][:, LAGS.index(4)]
    return dict(
        exit_tv=tv(p, q).max(),
        history_gap=np.ptp(contrast, axis=1).max(),
        survival=surv.max(),
        tail=surv[:, np.array(CURVE) >= 8].max(),
        joint=np.abs(pred["early"] - ref["early"]).max(),
        corr=np.abs(pred["corr"] - ref["corr"]).max() if n > 2 else np.nan,
        lag_tv=tv(lag, ref["lag"]).max(),
        mfpt_log=np.abs(np.log(pred["hit"][positive] / ref["hit"][positive])).max(),
        compose_tv=tv(split, lag[:, LAGS.index(4)]).max(),
    )
