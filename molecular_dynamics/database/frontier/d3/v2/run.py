"""Independently held-out domains. Fit occupancy on contact windows, never on reference answers."""

from itertools import product
from time import perf_counter

import numpy as np

from study import BASE, read, write

OBS = BASE / "sampling/observations.npz"
EXTERNAL = BASE / "b1/v2/external/inputs"
REF = BASE / "d1/v2/transfer/runs/2026-12-29-D1-E02/long/heldout.npz"
ARMS = ["full", "drop_representative", "drop_transition", "drop_return", "drop_no_exit"]
METRICS = ["near", "rare", "calibration"]
CONFIG = list(product([2, 4], [2, 4], [1, 2], [50, 100, 200]))
SEEDS = 8


def pack(d, bits):
    keep = (d >= 0.65) & (d < 0.95)
    return ((d[keep] - 0.65) * 100).astype(int), bits[..., keep]


def development():
    z = np.load(OBS)
    for k in sorted(z.files):
        if not k.endswith("_r"):
            continue
        d = z[k] / 10
        yield k[:-2], pack(d, np.unpackbits(z[k[:-2] + "_bits"], axis=-1, count=len(d)))


def test(path, ref):
    z = np.load(path)
    i, j = z["ij"].astype(int) - 1
    x = ref[path.stem + "_initial"]
    assert np.array_equal(z["frames"], np.arange(400))
    return pack(
        np.linalg.norm(x[i] - x[j], axis=1),
        np.unpackbits(z["contacts"], axis=-1, count=len(i)),
    )


def shards(b, c):
    # Per contact and 10-frame window: occupied, persistent change, short return, unoccupied.
    x = c[:, :, :200].reshape(5, 5, 20, 10, -1)
    count = x.sum(3)
    flips = np.count_nonzero(np.diff(x, axis=3), axis=3)
    category = np.select(
        [count == 10, count == 0, (flips >= 2) & (x[:, :, :, 0] == x[:, :, :, -1])],
        [1, 4, 3],
        default=2,
    )
    blocks = np.zeros((5, 5, 20, 5, 30, 3))
    for index in np.ndindex(5, 5, 20):
        for arm in range(5):
            active = category[index] != arm
            blocks[index + (arm, slice(None), 0)] = np.bincount(
                b[active], count[index][active], minlength=30
            )
            blocks[index + (arm, slice(None), 1)] = 10 * np.bincount(
                b[active], minlength=30
            )
            blocks[index + (arm, slice(None), 2)] = np.bincount(
                b[active], flips[index][active], minlength=30
            )
    return blocks


def predict(out):
    start = perf_counter()
    data = dict(development())
    prep = np.array([shards(*pair) for pair in data.values()])
    rows = []
    elapsed = perf_counter() - start
    costs = []
    for seed in range(SEEDS):
        rng = np.random.default_rng(710 + seed)
        domains, temperatures, replicas = [rng.permutation(5) for _ in range(3)]
        for nd, nt, nr, nf in CONFIG:
            t = perf_counter()
            tensor = prep[
                np.ix_(
                    domains[:nd], temperatures[:nt], replicas[:nr], np.arange(nf // 10)
                )
            ].sum((0, 2, 3))
            hist = np.zeros((5, 5, 30, 3))
            hist[:, temperatures[:nt]] = tensor.transpose(1, 0, 2, 3)
            # Fixed shrinkage towards the pooled contact estimate when a temperature has few windows.
            avg = hist.sum(1)
            prior = (avg[:, :, 0] + 1) / (avg[:, :, 1] + 2)
            prob = (hist[..., 0] + 200 * prior[:, None]) / (hist[..., 1] + 200)
            event_prior = (avg[:, :, 2] + 1) / (0.9 * avg[:, :, 1] + 2)
            event_rate = (hist[..., 2] + 200 * event_prior[:, None]) / (
                0.9 * hist[..., 1] + 200
            )
            key = dict(
                seed=seed,
                domains=nd,
                temperatures=nt,
                replicas=nr,
                length=nf,
                frames=nd * nt * nr * nf,
            )
            costs.append(
                dict(
                    **key,
                    selected_domain=" ".join(np.array(list(data))[domains[:nd]]),
                    t_index=" ".join(map(str, temperatures[:nt])),
                    rep=" ".join(map(str, replicas[:nr])),
                    fit_s=perf_counter() - t,
                    shared_prepare_s=elapsed,
                )
            )
            for idx, arm in enumerate(ARMS):
                rows.append(
                    dict(
                        **key,
                        arm=arm,
                        support=int(avg[idx, :, 1].sum()),
                        observed_flips=int(avg[idx, :, 2].sum()),
                        flips_per_step=" ".join(map(str, event_rate[idx].ravel())),
                        p=" ".join(map(str, prob[idx].ravel())),
                    )
                )
    write(out / "fits.csv", costs)
    write(out / "predictions.csv", rows)
    return [OBS]


def score(out):
    models = read(out / "predictions.csv")
    prob = np.array([np.fromstring(r["p"], sep=" ") for r in models]).reshape(
        len(models), 5, 30
    )
    predicted_flips = np.array(
        [np.fromstring(r["flips_per_step"], sep=" ") for r in models]
    ).reshape(len(models), 5, 30)
    extra = []
    ref = np.load(REF)
    inputs = sorted(EXTERNAL.glob("*.npz"))
    details = []
    losses = []
    for path in inputs:
        b, c = test(path, ref)
        y = c.mean(2)
        pred = prob[:, :, b]
        # Only within-window intervals count. No transitions across disjoint windows or replicas.
        events = (
            np.count_nonzero(np.diff(c.reshape(5, 5, 40, 10, -1), axis=3), axis=(2, 3))
            / 360.0
        )
        for rep in range(5):
            per_model = abs(predicted_flips[:, :, b] - events[:, rep]).mean((1, 2))
            for idx, arm in enumerate(ARMS):
                v = per_model.reshape(SEEDS, len(CONFIG), 5)[:, -1, idx]
                extra.append(
                    dict(
                        domain=path.stem,
                        replica=rep,
                        arm=arm,
                        frames=6400,
                        flip_mae=v.mean(),
                    )
                )
        near = b >= 15
        assert near.any()
        refvalues = []
        for rep in range(5):
            truth = y[:, rep]
            mask = (truth > 0) & (truth <= 0.1)
            err = pred - truth
            # Prediction bins pool all five temperatures within each reference replica.
            q = (pred * 10).astype(int)
            ece = (
                sum(abs(np.sum(err * (q == i), axis=(1, 2))) for i in range(10))
                / truth.size
            )
            assert mask.any()
            refvalues.append(
                np.stack(
                    [abs(err[..., near]).mean((1, 2)), abs(err[:, mask]).mean(1), ece],
                    axis=1,
                )
            )
        scores = np.array(refvalues)
        losses.append(scores)
        for i, m in enumerate(models):
            details.append(
                dict(
                    domain=path.stem,
                    **{k: m[k] for k in list(m)[:7]},
                    **dict(zip(METRICS, scores[:, i].mean(0), strict=True)),
                    **{
                        k + "_rep": " ".join(map(str, scores[:, i, j]))
                        for j, k in enumerate(METRICS)
                    },
                )
            )
    write(out / "flips.csv", extra)
    write(out / "ablation.csv", details)
    # Full pairing across training permutations, whole domains and complete held-out replicas.
    loss = np.array(losses).reshape(4, 5, SEEDS, len(CONFIG), 5, 3)
    rng = np.random.default_rng(409)
    di = rng.integers(4, size=(3000, 4, 1, 1))
    ri = rng.integers(5, size=(3000, 4, 5, 1))
    si = rng.integers(SEEDS, size=(3000, 1, 1, SEEDS))
    curve = []
    for i, (nd, nt, nr, nf) in enumerate(CONFIG):
        frames = nd * nt * nr * nf
        # Within a matched budget, baseline favors more domains, temperatures, then more replicas.
        j = max(k for k, conf in enumerate(CONFIG) if np.prod(conf) == frames)
        for a, arm in enumerate(ARMS):
            baseline = j if a == 0 else i
            raw = loss[:, :, :, i, a]
            diff = raw - loss[:, :, :, baseline, 0]
            u = diff[di, ri, si].mean((1, 2, 3))
            for k, metric in enumerate(METRICS):
                curve.append(
                    dict(
                        config=i,
                        domains=nd,
                        temperatures=nt,
                        replicas=nr,
                        length=nf,
                        frames=frames,
                        arm=arm,
                        baseline=baseline,
                        metric=metric,
                        mae=raw[..., k].mean(),
                        delta=diff[..., k].mean(),
                        lo=np.quantile(u[:, k], 0.025),
                        hi=np.quantile(u[:, k], 0.975),
                        upper3=np.quantile(u[:, k], 1 - 0.05 / 3),
                    )
                )
    write(out / "curve.csv", curve)
    return [REF, *inputs]


def check(out):
    scores = read(out / "curve.csv")
    assert len(scores) == len(CONFIG) * len(ARMS) * 3
    assert all(int(r["frames"]) == np.prod(CONFIG[int(r["baseline"])]) for r in scores)
    assert len(read(out / "ablation.csv")) == 4 * SEEDS * len(CONFIG) * 5
    for row in read(out / "predictions.csv"):
        assert 0 < int(row["support"]) and np.fromstring(row["p"], sep=" ").shape == (
            150,
        )
