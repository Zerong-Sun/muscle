"""Score whole unseen 1D profiles after checking a separate forecast receipt."""

import json
import sys
import time
from pathlib import Path

import numpy as np

from .freeze import (
    ARMS,
    HERE,
    HSQC,
    PROTOCOL,
    TEMPS,
    TRAIN_SHA256,
    N,
    digest,
    dump,
    read,
    write,
)

PEAKS = HERE / "sources/peaks.csv"
PEAK_SHA256 = "369f3c7e928525f8c70d8ccdb30024a5c3d5e754282f0ffde66a31c698cd831a"
LABELS = ("Ile79_HG13", "Leu85_HD1", "Ile93_HD2", "Ile79_HD1")
OUTPUTS = ("observables.csv", "sensitivity.csv", "compatible.csv", "summary.csv")


def load_predictions(out, receipt):
    lock = out / "lock.json"
    if receipt != digest(lock):
        raise ValueError("Invalid forecast receipt")
    data = json.loads(lock.read_text())
    if (
        data["generator"] != digest(HERE / "freeze.py")
        or data["hsqc"] != TRAIN_SHA256
        or digest(HSQC) != TRAIN_SHA256
        or data["predictions"] != digest(out / "predictions.csv")
        or data["protocol"] != PROTOCOL
        or data["n"] != N
        or data["arms"] != list(ARMS)
    ):
        raise ValueError("Changed forecast or protocol")
    train = read(out / "predictions.csv")
    if any(int(r["K"]) in map(int, r["prior_K"].split()) for r in train):
        raise ValueError("Leaking free prior")
    return train, data["largest_predicted_separation_K"]


def compatible(lo, hi, area, radius):
    """Tight componentwise folded ranges with unknown positive peak-specific scales.

    Eliminate scale s_j from y_ij - r <= s_j p_i <= y_ij + r. For every pair
    p_i >= (y_ij-r)/(y_kj+r) * p_k. Propagate multiplicative inequalities and
    reject cycles with product above one. The extremal vectors are each feasible.
    """
    if (
        lo.ndim != 1
        or hi.shape != lo.shape
        or area.ndim != 2
        or area.shape[0] != len(lo)
        or area.shape[1] == 0
        or not np.isfinite(area).all()
        or not np.isfinite([lo, hi]).all()
        or not 0 <= radius < area.min()
        or np.any(lo <= 0)
        or np.any(lo > hi)
        or np.any(hi > 1)
    ):
        raise ValueError("Invalid compatibility problem")
    ratios = ((area[:, None, :] - radius) / (area[None, :, :] + radius)).max(axis=2)
    np.fill_diagonal(ratios, 1)
    for k in range(len(lo)):
        ratios = np.maximum(ratios, ratios[:, k, None] * ratios[None, k, :])
        if np.any(np.diag(ratios) > 1 + 1e-12):
            return None
    lower = np.max(ratios * lo, axis=1)
    upper = np.min(hi[:, None] / ratios, axis=0)
    if np.any(lower > upper + 1e-12):
        return None
    for p in (lower, upper):
        s_min = ((area - radius) / p[:, None]).max(axis=0)
        s_max = ((area + radius) / p[:, None]).min(axis=0)
        if np.any(s_min > s_max + 1e-8):
            raise ArithmeticError("Failed scale witness")
    return lower, upper


def diagnostic(lo, hi, area):
    # This joint test is computed only after grading. No updated fit goes to the predictor.
    left, right = 0.0, float(area.min() / 2)
    if compatible(lo, hi, area, right) is None:
        raise ValueError("Scan range too narrow")
    for _ in range(48):
        mid = (left + right) / 2
        if compatible(lo, hi, area, mid) is None:
            left = mid
        else:
            right = mid
    rows = []
    for j in [None, *range(len(LABELS))]:
        name = "joint" if j is None else LABELS[j]
        obs = area if j is None else area[:, j : j + 1]
        for radius in (1, 2, 5):
            limits = compatible(lo, hi, obs, radius)
            for i, k in enumerate(TEMPS):
                rows.append(
                    {
                        "readout": name,
                        "pixel_radius": radius,
                        "K": k,
                        "feasible": limits is not None,
                        "unfolded_min": 1 - limits[1][i] if limits else None,
                        "unfolded_max": 1 - limits[0][i] if limits else None,
                    }
                )
    return rows, right


def profile(a):
    return a / a.mean(axis=0)


def perturbation_bounds(area, radius):
    """Marginal bounds on normalized areas with errors of at most radius on each mark."""
    n = len(area)
    total = area.sum(axis=0)
    return (
        n * (area - radius) / (total + (n - 2) * radius),
        n * (area + radius) / (total - (n - 2) * radius),
    )


def compare(pred, center, lo, hi, area, chosen):
    observed = profile(area)
    base_loss = np.abs(pred[:, 0] - center).mean()
    observations, sensitivity, summary = [], [], []
    for scale, factor in (("constant", 1.0), ("inverse_T", 293.0 / np.array(TEMPS))):
        free = profile(pred[:, 0] * factor)[:, None]
        for a, arm in enumerate(ARMS):
            p = pred[:, a]
            estimate = profile(p * factor)[:, None]
            err = np.abs(estimate - observed)
            delta = err - np.abs(free - observed)
            fit = np.abs(p - center).mean()
            for i, k in enumerate(TEMPS):
                for j, label in enumerate(LABELS):
                    observations.append(
                        {
                            "scale": scale,
                            "arm": arm,
                            "K": k,
                            "reporter": label,
                            "primary_contrast": bool(k == chosen and scale == "constant"),
                            "held_area_px": area[i, j],
                            "observed": observed[i, j],
                            "predicted": estimate[i, 0],
                            "abs_error": err[i, j],
                            "change_vs_free": delta[i, j],
                        }
                    )
            for radius in (1, 2):
                low, high = perturbation_bounds(area, radius)
                ends = [np.abs(estimate - v) - np.abs(free - v) for v in (low, high)]
                for j in [None, *range(len(LABELS))]:
                    sl = slice(None) if j is None else j
                    sensitivity.append(
                        {
                            "scale": scale,
                            "arm": arm,
                            "reporter": "all" if j is None else LABELS[j],
                            "pixel_radius": radius,
                            "change_lower": np.minimum(*ends)[:, sl].mean(),
                            "change_center": delta[:, sl].mean(),
                            "change_upper": np.maximum(*ends)[:, sl].mean(),
                        }
                    )
            worse = int((delta.mean(axis=0) > 1e-12).sum())
            guard = "baseline"
            if a > 0:
                if fit < base_loss and worse:
                    guard = "stop"
                elif fit >= base_loss:
                    guard = "no_fit_gain"
                else:
                    guard = "no_channel_regression"
            summary.append(
                {
                    "scale": scale,
                    "arm": arm,
                    "hsqc_mae": fit,
                    "n_in_band": int(((p >= lo) & (p <= hi)).sum()),
                    "profile_mae": err.mean(),
                    "change_vs_free": delta.mean(),
                    "worse_profiles": worse,
                    "better_K": int((delta.mean(axis=1) < -1e-12).sum()),
                    "at_chosen_K_mae": err[TEMPS.index(chosen)].mean(),
                    "guard": guard,
                }
            )
    return observations, sensitivity, summary


def evaluate(out, receipt):
    train, chosen = load_predictions(out, receipt)
    if digest(PEAKS) != PEAK_SHA256:
        raise ValueError("Changed 1D source")
    area = np.array([[263 - float(r[j + "_y"]) for j in LABELS] for r in read(PEAKS)])
    pred = np.array([[float(r[a]) for a in ARMS] for r in train])
    lo, hi, center = (np.array([float(r[f]) for r in train]) for f in ("lo", "hi", "hsqc_folded"))
    observables, sensitivity, summary = compare(pred, center, lo, hi, area, chosen)
    intervals, threshold = diagnostic(lo, hi, area)
    return (observables, sensitivity, intervals, summary), threshold


def score(out, receipt):
    start, cpu = time.perf_counter(), time.process_time()
    rows, threshold = evaluate(out, receipt)
    for name, table in zip(OUTPUTS, rows, strict=True):
        write(out / name, table)
    dump(
        out / "audit.json",
        {
            "receipt": receipt,
            "scorer": digest(Path(__file__)),
            "holdout": PEAK_SHA256,
            "outputs": {name: digest(out / name) for name in OUTPUTS},
            "post_score_min_common_pixel_radius": threshold,
            "wall_seconds": time.perf_counter() - start,
            "cpu_seconds": time.process_time() - cpu,
        },
    )
    return threshold


def verify(out):
    audit = json.loads((out / "audit.json").read_text())
    if (
        audit["scorer"] != digest(Path(__file__))
        or audit["holdout"] != PEAK_SHA256
        or audit["outputs"] != {name: digest(out / name) for name in OUTPUTS}
    ):
        raise ValueError("Changed score artifacts")
    rows, threshold = evaluate(out, audit["receipt"])
    if abs(threshold - audit["post_score_min_common_pixel_radius"]) > 1e-10:
        raise ValueError("Inconsistent bound")
    import csv

    for name, table in zip(OUTPUTS, rows, strict=True):
        with (out / name).open() as f:
            for saved, calc in zip(csv.DictReader(f), table, strict=True):
                for key, value in calc.items():
                    if isinstance(value, (float, np.floating)):
                        if not np.isclose(float(saved[key]), value, rtol=0, atol=1e-11):
                            raise ValueError("Score mismatch")
                    elif ("" if value is None else str(value)) != saved[key]:
                        raise ValueError("Record mismatch")
    return threshold


if __name__ == "__main__":
    mode, path, *args = sys.argv[1:]
    if mode == "verify" and not args:
        print(verify(Path(path)))
    elif mode == "score" and len(args) == 1:
        print(score(Path(path), args[0]))
    else:
        raise SystemExit("Use score DIRECTORY RECEIPT or verify DIRECTORY")
