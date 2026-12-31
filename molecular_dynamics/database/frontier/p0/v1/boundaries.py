"""Influence analysis only. No refitting, relabelling or independent intake."""

import sys

import numpy as np
from records import ROOT, load, read, save

sys.path.insert(0, str(ROOT / "b1/v2/replicas"))
import followup as f

f.validate_inputs()
original = load(f.MD / "states.json")
cfg = original["protocol"]
held = {t: d for domain, t, d in f.f.real() if domain == f.DOMAIN and t in f.TEMPS}
old = f.BASE / "results/2026-12-29/01-tail"
variants, lives, events, influence, decisions = [], [], [], [], []


def agreement(x, y):
    return [np.sum((x == i) & (y == i)) / max(1, np.sum((x == i) | (y == i))) for i in (0, 1)]


gaps = []
for t, d in held.items():
    case = next(r for r in original["cases"] if r["case"] == f"1kwgA03_{t}K")
    models = f.fit_variants(d, cfg, case)
    with np.load(f.INPUT / "tails.npz") as a:
        tracks = f.extend(d, a, t, False)
    n = min(len(r["geometry"]) for r in tracks)
    tag = dict(K=t, frames_per_replica=n)
    reports, stats, failed, unstable = f.classify(tracks, models, cfg, n)
    frozen = [
        v for v in read(old / "variants.csv") if v["window"] == "extended" and int(v["temp_K"]) == t
    ]
    assert len(reports) == len(frozen) == 13
    for r, v in zip(reports, frozen, strict=True):
        assert r["variant"] == v["variant"] and str(r["passed"]) == v["passed"]
        assert np.isclose(r["iou"], float(v["iou"])) and r["failures"] == v["failures"]
        variants.append(dict(**tag, **r))
    decisions.append(
        dict(
            **tag,
            new_replicas=0,
            missing=3,
            failed=" ".join(failed),
            unstable=" ".join(unstable),
            use="continuous_only",
        )
    )
    for r in stats:
        if r["variant"] in ("primary", "contacts", "lag8"):
            lives.append(dict(**tag, **r))
    for key in ("primary", "contacts", "lag8"):
        spec, model = models[key]
        q = f.modes.project(np.stack([x[spec["feature"]][:n] for x in tracks]), model)
        labels, logs, _, _ = f.ex.measure(q, model, spec, cfg)
        for rid, log in zip(f.REPS, logs, strict=True):
            for e in log:
                events.append(dict(**tag, variant=key, replica=rid, **e))
        if key == "primary":
            primary = labels
        # Resolve the arbitrary sign ONCE on the full panel, keeping unassigned labels.
        alt = np.where(labels < 0, -1, 1 - labels)
        flip = min(agreement(primary, alt)) > min(agreement(primary, labels))
        aligned = alt if flip else labels
        if key != "primary":
            for rid, geom, other in zip(f.REPS, primary, aligned, strict=True):
                for side in (0, 1):
                    gap = (geom == side) & (other < 0)
                    edges = np.flatnonzero(np.diff(np.r_[False, gap, False])).reshape(-1, 2)
                    gaps.append(
                        dict(
                            **tag,
                            variant=key,
                            replica=rid,
                            side=side,
                            assigned=int((geom == side).sum()),
                            missing=int(gap.sum()),
                            intervals=len(edges),
                            longest_frames=max((b - a for a, b in edges), default=0),
                            ranges_half_open=" ".join(f"{a}-{b}" for a, b in edges),
                        )
                    )
        for omit in (None, *f.REPS):
            mask = np.array([i != omit for i in f.REPS])
            x, y, z = primary[mask], aligned[mask], q[mask]
            a, b = agreement(x, y)
            central = int((np.abs(z) <= 0.25).sum())
            peak = min(int((np.abs(z - s) <= 0.25).sum()) for s in (-1, 1))
            influence.append(
                dict(
                    **tag,
                    variant=key,
                    omit=omit or "none",
                    flip=flip,
                    iou0=a,
                    iou1=b,
                    worst=min(a, b),
                    central=central,
                    smaller_peak=peak,
                    valley=central / peak if peak else None,
                    opposite=int(((x >= 0) & (y >= 0) & (x != y)).sum()),
                    only_primary=int(((x >= 0) & (y < 0)).sum()),
                    only_variant=int(((x < 0) & (y >= 0)).sum()),
                )
            )
save("b1_gate", decisions)
save("b1_variants", variants)
save("b1_life", lives)
save("b1_events", events)
save("b1_influence", influence)
save("b1_gaps", gaps)
