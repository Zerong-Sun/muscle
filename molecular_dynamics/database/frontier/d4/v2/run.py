"""Condition ranking on separate structural and spectroscopy outcomes, never on activity."""

import json
from pathlib import Path
from time import perf_counter

import numpy as np

from study import BASE, bootstrap, read, write

HERE = Path(__file__).parent
SEQ = BASE / "d1/v1/runs/2026-12-29-D1-001/panel.npz"
HOLD = BASE / "d1/v2/transfer/runs/2026-12-29-D1-E02/input/sequences.json"
TRAIN = BASE / "b1/v1/inputs"
TEST = BASE / "b1/v2/external/inputs"
OBS = BASE / "sampling/observations.npz"
NMR = BASE / "a3/v1/nmr"
HSQC = NMR / "results/2026-12-29/run-01/predictions.csv"
PEAKS = NMR / "sources/peaks.csv"
ARMS = {"sequence": 4, "contact": 5, "exposure": 8, "crossings": 10}


def features(path, seq, obs):
    d = path.stem
    z = np.load(path)
    if path.parent == TEST:
        c = np.unpackbits(z["contacts"][:, :2], axis=-1, count=z["ij"].shape[1])
    else:
        r = obs[d + "_r"]
        c = np.unpackbits(obs[d + "_bits"][:, :2], axis=-1, count=len(r))[..., r < 9.5]
    sasa = z["geometry"][:, :2, :, -8:] / 1000
    t = (z["temperatures"].astype(float) - 320) / 130
    return np.column_stack(
        [
            t,
            t**2,
            np.full(5, len(seq)),
            np.full(5, sum(seq.count(a) for a in "IVLFW") / len(seq)),
            c.mean((1, 2, 3)),
            np.quantile(sasa, [0.1, 0.5, 0.9], axis=(1, 2, 3)).T,
            *[(c[:, :, lag:] != c[:, :, :-lag]).mean((1, 2, 3)) for lag in [1, 10]],
        ]
    )


def response(path):
    return np.load(path)["geometry"][:, 2:, :, :28].mean((2, 3)) / 1000


def fit(x, y, z):
    center, scale = x.mean(0), x.std(0)
    scale[scale < 1e-10] = 1.0
    a = (x - center) / scale
    return y.mean() + (z - center) / scale @ np.linalg.solve(
        a.T @ a + 5 * np.eye(x.shape[1]), a.T @ (y - y.mean())
    )


def predict(out):
    dev, held = sorted(TRAIN.glob("*.npz")), sorted(TEST.glob("*.npz"))
    obs = np.load(OBS)
    seq = np.load(SEQ)
    testseq = json.loads(HOLD.read_text())
    x = np.stack([features(p, str(seq[p.stem + "_seq"]), obs) for p in dev])
    y = np.stack([response(p).mean(1) for p in dev])
    rows = []
    for p in held:
        v = features(p, testseq[p.stem], obs)
        for arm, n in ARMS.items():
            for omit in [-1, 0, 1, 2, 3, 4]:
                t = perf_counter()
                k = np.arange(5) != omit
                pred = fit(x[k, :, :n].reshape(-1, n), y[k].ravel(), v[:, :n])
                rows.append(
                    dict(
                        domain=p.stem,
                        arm=arm,
                        omitted=omit,
                        distance_nm=" ".join(map(str, pred)),
                        elapsed_s=perf_counter() - t,
                    )
                )
    write(out / "predictions.csv", rows)
    temp = read(HSQC)
    pairs = []
    for i, j in zip(*np.triu_indices(5, 1), strict=True):
        a, b = temp[i], temp[j]
        for arm in ["free", "guided", "hsqc_folded", "interval"]:
            value = arm if arm != "interval" else "hsqc_folded"
            sign = np.sign(float(b[value]) - float(a[value]))
            if arm == "interval" and max(float(a["lo"]), float(b["lo"])) <= min(
                float(a["hi"]), float(b["hi"])
            ):
                sign = 0
            pairs.append(dict(first=a["K"], second=b["K"], method=arm, sign=int(sign)))
    write(out / "nmr_order.csv", pairs)
    return [*dev, *held, SEQ, HOLD, OBS, HSQC, HERE / "coverage.json"]


def score(out):
    i, j = np.triu_indices(5, 1)
    rows = []
    pred = read(out / "predictions.csv")
    for p in sorted(TEST.glob("*.npz")):
        observed = response(p)
        for arm in ARMS:
            vals = np.array(
                [
                    np.fromstring(r["distance_nm"], sep=" ")
                    for r in pred
                    if r["domain"] == p.stem and r["arm"] == arm
                ]
            )
            order = np.sign(vals[:, j] - vals[:, i])
            stable = np.all(order == order[0], axis=0)
            for rep in range(3):
                y = observed[:, rep]
                ref = np.sign(y[j] - y[i])
                rows.append(
                    dict(
                        domain=p.stem,
                        arm=arm,
                        replica=rep + 2,
                        mae_nm=abs(vals[0] - y).mean(),
                        accuracy=(order[0] == ref).mean(),
                        stable=stable.mean(),
                        stable_correct=int(((order[0] == ref) & stable).sum()),
                        stable_pairs=int(stable.sum()),
                    )
                )
    write(out / "design_eval.csv", rows)
    contrasts = []
    for metric in ["accuracy", "mae_nm", "stable"]:
        base = np.array([r[metric] for r in rows if r["arm"] == "sequence"]).reshape(
            4, 3
        )
        for arm in ARMS:
            a = np.array([r[metric] for r in rows if r["arm"] == arm]).reshape(4, 3)
            contrasts.append(
                dict(
                    metric=metric,
                    arm=arm,
                    value=a.mean(),
                    **bootstrap((a - base).mean(1)),
                )
            )
    write(out / "contrasts.csv", contrasts)
    peaks = {r["K"]: r for r in read(PEAKS)}
    pairs = []
    for r in read(out / "nmr_order.csv"):
        a, b = peaks[r["first"]], peaks[r["second"]]
        for k in a:
            if not k.endswith("_y"):
                continue
            sign = int(r["sign"])
            diff = float(a[k]) - float(b[k])
            pairs.append(
                dict(
                    **r,
                    reporter=k,
                    delta_px=diff,
                    robust=int(abs(diff) > 4),
                    answer=int(sign != 0),
                    correct=int(np.sign(diff) == sign) if sign else "",
                )
            )
    write(out / "peaks.csv", pairs)
    return [PEAKS, *sorted(TEST.glob("*.npz"))]


def check(out):
    assert (
        len(read(out / "design_eval.csv")) == 48 and len(read(out / "peaks.csv")) == 160
    )
    assert json.loads((HERE / "coverage.json").read_text())["assays"]["paired"] == 0
    assert all(0 <= float(r["accuracy"]) <= 1 for r in read(out / "design_eval.csv"))
