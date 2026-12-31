"""Compare physical-target, flattened and importance-restored histograms."""

import json
from pathlib import Path

import bank33 as b
import numpy as np


def tv(p, q):
    return float(0.5 * abs(p - q).sum())


def backbone(p):
    return p.reshape(b.B, b.K).sum(1)


def hist(path, offset):
    w = b.norm(offset[path.ravel()])
    return np.bincount(path.ravel(), weights=w, minlength=b.B * b.K), float(1 / (w @ w) / len(w))


def analyze(domain):
    root = b.HERE / "results" / domain
    with np.load(root / "bank.npz") as z:
        logp = -z["energy"] / b.f.RT
        pi = b.norm(logp)
        state = z["states"]
        lib = np.repeat(state, b.K)
        proj = np.eye(3)[lib + 1]
        with np.load(b.f.INTERNAL / "data" / (domain + ".npz")) as raw:
            pairs = b.f.geometry(domain)[2]
            ref = b.f.label(b.f.distances(raw["refs"][2:].astype(float), pairs))
            freq = np.eye(3)[ref + 1].mean(1)
        summary = dict(
            states=state.tolist(),
            exact_backbone=backbone(pi).tolist(),
            exact_local=(pi @ proj).tolist(),
            held=freq.tolist(),
            external_tv=tv(pi @ proj, freq.mean(0)),
        )
        for arm in ("direct", "expanded", "restored"):
            source = "expanded" if arm == "restored" else arm
            path = z[source]
            before, after = lib[path[:-1]], lib[path[1:]]
            weights = z["logz"] if arm == "restored" else np.zeros_like(logp)
            est, frac = hist(path[1:], weights)
            flow = lib[path]
            summary[arm] = dict(
                take=int(z[source + "_take"].sum()),
                steps=after.size,
                closed_to_open=int(((before == -1) & (after == 1)).sum()),
                open_to_closed=int(((before == 1) & (after == -1)).sum()),
                both_chains=int(((flow.max(0) == 1) & (flow.min(0) == -1)).sum()),
                weight_fraction=frac,
                backbone_tv=tv(backbone(pi), backbone(est)),
                joint_tv=tv(pi, est),
                state_tv=tv(pi @ proj, est @ proj),
                observed=(est @ proj).tolist(),
                external_tv=tv(est @ proj, freq.mean(0)),
                chains_joint_tv=[tv(hist(row, weights)[0], pi) for row in path[1:].T],
            )
        return summary


if __name__ == "__main__":
    Path("results/summary.json").write_text(
        json.dumps({d: analyze(d) for d in b.f.DOMAINS}, indent=2) + "\n"
    )
