"""Contact stratification at matched nominal production budgets. No molecular simulation."""
import csv
from itertools import combinations
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
TEMPS = (320, 348, 379, 413, 450)
FRAMES = 400
METHODS = (("4x1", 4, 1), ("2x2", 2, 2), ("1x4", 1, 4),
           ("4x5", 4, 5), ("4x25", 4, 25), ("4x100", 4, 100),
           ("2x200", 2, 200), ("1x400", 1, 400))


def write(name, rows):
    with (HERE / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_all():
    with (HERE / "source.csv").open() as f:
        names = [r["domain"] for r in csv.DictReader(f)]
    data = {}
    with np.load(HERE / "observations.npz") as z:
        for name in names:
            ref, ij = z[name + "_r"], z[name + "_ij"]
            y = np.unpackbits(z[name + "_bits"], count=len(ref), axis=-1)
            assert y.shape == (5, 5, FRAMES, len(ref))
            assert np.all(ij[1].astype(int) - ij[0] >= 4)
            use = ref < 9.5
            data[name] = (ref[use], ij[:, use], y[..., use])
    return data


def partitions(y):
    # Five ordered holdouts, each with four distinct sources and one disjoint target.
    train = np.array([[r for r in range(5) if r != k] for k in range(5)])
    assert all(k not in row for k, row in enumerate(train))
    return y[train], y.mean(axis=1)


def state_ids(ref, votes):
    # Strata are fixed before calibration. Distance in Å, 0..4 votes at first saved frame.
    groups = np.searchsorted([6., 7., 8., 8.5, 9.], ref, side="right")
    return groups * 5 + votes


def calibrate(data, excluded, t):
    # Only other domains. Map (temperature, reference distance, 4-vote count)
    # to historical occupancy in a FIFTH, separate replicate.
    counts, values = [], []
    for domain, (ref, _, series) in data.items():
        if domain != excluded:
            train, target = partitions(series[t])
            votes = train[:, :, 0].sum(1, dtype=int)
            counts.append(state_ids(ref, votes).ravel())
            values.append(target.ravel())
    keys, truth = np.concatenate(counts), np.concatenate(values)
    means = np.arange(30) % 5 / 4.
    medians = means.copy()
    sizes = np.bincount(keys, minlength=30)
    for key in np.flatnonzero(sizes):
        group = truth[keys == key]
        means[key], medians[key] = group.mean(), np.median(group)
    return means, medians, sizes


def certificate(x, y):
    """Lower AND upper bounds on best common simplex fit to the reference, post hoc.

    For every h in [-1,1]^n, min_i <x_i-y,h>/n lower-bounds the error of every
    nonnegative weighted mean. A primal-dual iteration finds feasible witnesses;
    the bound itself does not depend on numerical convergence.
    """
    r = x.astype(float) - y
    missing = np.where(x.min(0) == x.max(0), np.abs(r[0]), 0.)
    lower = missing.mean()
    upper = np.abs(r.mean(0)).mean()
    h = np.sign(r.mean(0))
    w = np.full(len(x), 1/len(x))
    for step in range(1, 201):
        vals = (r * h).mean(1)
        lower = max(lower, vals.min())
        delta = (w[:, None] * r).sum(0)
        upper = min(upper, np.abs(delta).mean())
        if upper - lower < 1e-6:
            break
        # Fictitious play, averaging the two best responses to date.
        h += (np.sign(delta) - h) / (step + 1)
        w *= step / (step + 1)
        w[vals.argmin()] += 1 / (step + 1)
    assert lower <= upper + 1e-10
    return missing, lower, upper


def summary(rows, group_keys, fields):
    groups = {}
    for row in rows:
        key = tuple(row[f] for f in group_keys)
        groups.setdefault(key, []).append(row)
    return [dict(zip(group_keys, k), n=len(v),
                 **{f: np.mean([r[f] for r in v]) for f in fields})
            for k, v in groups.items()]


def score(pred, target):
    # Prediction shape (held-out replica, input combination, pair)
    err = pred - target[:, None, :]
    assert pred.min() >= 0 and pred.max() <= 1
    return dict(mae=abs(err).mean(), global_mae=abs(err.mean(-1)).mean(),
                large=(abs(err) >= .25 - 1e-12).mean(),
                worst=abs(err).max())


def run():
    data = read_all()
    scores, bounds, examples = [], [], []
    for domain, (ref, ij, series) in data.items():
        for t, temp in enumerate(TEMPS):
            raw, held = partitions(series[t])
            mn, md, sizes = calibrate(data, domain, t)
            for label, region in (("native", ref < 8), ("near_new", ref >= 8)):
                x, y = raw[..., region], held[..., region]
                votes = x[:, :, 0].sum(1, dtype=int)
                ids = state_ids(ref[region], votes)
                meta = dict(domain=domain, temp_K=temp, scope=label, pairs=int(region.sum()))
                forecasts = {"static": np.broadcast_to((ref[region] < 8), y.shape)[:, None],
                             "spaced_1x400": x[:, :, 99::100].mean(2),
                             "stratum_mean": mn[ids][:, None],
                             "stratum_median": md[ids][:, None]}
                for name, m, steps in METHODS:
                    subsets = np.array(list(combinations(range(4), m)))
                    pred = x[:, :, :steps].mean(2)[:, subsets].mean(2)
                    if name == "4x1":
                        np.testing.assert_array_equal(pred[:, 0], votes/4)
                    forecasts[name] = pred
                results = {key: score(pred, y) for key, pred in forecasts.items()}
                for key, metrics in results.items():
                    scores.append(dict(**meta, method=key, **metrics))

                cert = [certificate(x[k, :, 0], y[k]) for k in range(5)]
                unseen = np.stack([v[0] for v in cert])
                bound = np.mean([v[1] for v in cert])
                best = np.mean([v[2] for v in cert])
                assert unseen.mean() <= bound + 1e-10 <= results["4x1"]["mae"] + 1e-9
                base = results["1x400"]["mae"]
                bounds.append(dict(**meta, hidden_mae=unseen.mean(), simplex_lower=bound,
                                   simplex_upper=best, reference_mae=base,
                                   hidden_large=(unseen >= .25 - 1e-12).mean(),
                                   no_calibration_data=(sizes[ids] == 0).mean(),
                                   hidden_over_ref=int(unseen.mean() > base + 1e-10),
                                   lower_over_ref=int(bound > base + 1e-10)))
                # Illustrate the most severe unanimous error; never use it to train.
                k, p = np.unravel_index(unseen.argmax(), unseen.shape)
                examples.append(dict(**meta, heldout=k, i=ij[0, region][p], j=ij[1, region][p],
                                     reference_A=ref[region][p], short=votes[k,p]/4.,
                                     target=y[k,p], missing_error=unseen[k,p]))
    write("conditions.csv", scores)
    write("bounds.csv", bounds)
    write("failures.csv", examples)
    metrics = ("mae", "global_mae", "large", "worst")
    stats = ("hidden_mae", "simplex_lower", "simplex_upper", "reference_mae", "hidden_large",
             "no_calibration_data", "hidden_over_ref", "lower_over_ref")
    write("overall.csv", summary(scores, ("scope", "method"), metrics))
    write("by_temperature.csv", summary(scores, ("scope", "temp_K", "method"), metrics))
    write("limits.csv", summary(bounds, ("scope",), stats))
    write("limits_by_temperature.csv", summary(bounds, ("scope", "temp_K"), stats))


if __name__ == "__main__":
    run()
