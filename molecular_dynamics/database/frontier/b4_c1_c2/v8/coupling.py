"""Post hoc: did contacts far from the targeted residues also resemble the open state?"""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()

import evaluate as ev
import numpy as np

t = ev.t


def components(x):
    i, j = np.triu_indices(56, k=4)
    keep = ~np.isin(i, t.PAIRS.ravel()) & ~np.isin(j, t.PAIRS.ravel())
    i, j = i[keep], j[keep]
    target = np.linalg.norm(x[..., t.PAIRS[:, 0], :] - x[..., t.PAIRS[:, 1], :], axis=-1)
    state = ev.classify(target)
    contact = np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1) < 0.8
    return state, contact


def projection(x, closed, opened):
    d = opened - closed
    if d @ d <= 0:
        raise ValueError("undefined reference contrast")
    return (x - closed) @ d / (d @ d)


def diagnose():
    refs = np.load(ev.REFERENCE)["refs"]
    states, features = components(refs)
    centroids = []
    for role in (-1, 1):
        means = np.stack([f[s == role].mean(0) for s, f in zip(states, features, strict=True)])
        centroids.append(means)
    held = []
    for i in range(5):
        proto = [np.delete(z, i, axis=0).mean(0) for z in centroids]
        score = projection(features[i], *proto)
        held.append([float(score[states[i] == k].mean()) for k in (-1, 1)])
    a = np.load(t.A)
    _, ax = components(a["x0"][a["ca"]])
    all_proto = [c.mean(0) for c in centroids]
    data = dict(
        n_pairs=int(len(ax)),
        heldout_closed_open=held,
        mean_heldout=np.mean(held, axis=0).tolist(),
        start=float(projection(ax, *all_proto)),
    )
    for arm in ev.ARMS:
        x = np.stack([np.load(t.OUT / f"{arm}-{k}.npz")["paths"] for k in range(4)]).astype(float)
        s, f = components(x)
        value = projection(f, *all_proto)
        stats = dict(
            opened_per_frame=(s == 1).sum((0, 1, 2)).tolist(),
            closed_score=float(value[s == -1].mean()),
            terminal_score=float(value[..., -1].mean()),
        )
        if (s == 1).any():
            # Report both the frame-weighted mean and equal generating-block mean.
            stats.update(
                opened_score=float(value[s == 1].mean()),
                open_per_block=[float(z[g == 1].mean()) for z, g in zip(value, s, strict=True)],
                open_above_midpoint=int((value[s == 1] > 0.5).sum()),
            )
        data[arm] = stats
    return data


if __name__ == "__main__":
    data = diagnose()
    data["separate_analysis_s"] = perf_counter() - START
    t.save(t.HERE / "coupling.json", data)
