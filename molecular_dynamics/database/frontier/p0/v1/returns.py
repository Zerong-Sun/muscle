"""Long-record consistency check on old 320 K frames. No state or time transfer."""

import sys
from hashlib import sha256

import numpy as np
from records import ROOT, read, save

sys.path.insert(0, str(ROOT / "b2/v1"))
from survival import D, changes, contacts_string, displacement, group

basepath = ROOT / "b2/v2/results/2026-12-29_B2_002"
cases = read(basepath / "supported.csv")
assert len({c["placed_sha256"] for c in cases}) == len(cases) == 12
assert D["tail_frames"] == 3
by_start, by_rep, entries = [], [], []
for c in cases:
    d = c["domain"]
    with np.load(ROOT / f"b2/v1/inputs/{d}.npz") as a:
        ca = a["ca"]
        base = a["x0"][ca]
    with np.load(basepath / c["start"]) as a:
        placed = a["placed"]
        assert sha256(placed.tobytes()).hexdigest() == c["placed_sha256"]
        target = placed[ca]
    with np.load(ROOT / f"internal/data/{d}.npz") as a:
        refs = a["refs"]
        assert refs.shape == (5, 400, len(ca), 3) and np.isfinite(refs).all()
    pairs = np.array([s.split("-") for s in c["shared_pairs"].split()], int).T - 1
    assert changes(target, base, pairs, D["margin_nm"]).all()
    assert group(base, target, pairs, np.ones(pairs.shape[1], bool))
    starts = []
    for replica, trace in enumerate(refs):
        flips = changes(trace, base, pairs, D["margin_nm"])
        dist, _ = displacement(target, trace)
        inside = np.array([group(base, y, pairs, m) for y, m in zip(trace, flips, strict=True)])
        for mode, hit in [("contacts", inside), ("joint", inside & (dist <= 0.10))]:
            tag = dict(record=c["record_id"], replica=replica, mode=mode)
            times = np.flatnonzero(hit[1:] & ~hit[:-1]) + 1
            passed = unknown = 0
            for i in times:
                keep = flips[i : i + 3].all(0)
                status = "short"
                stable = hit[i : i + 3].all() and group(base, trace[i : i + 3], pairs, keep)
                if stable and i + 3 > len(trace):
                    status = "censored"
                    unknown += 1
                elif stable:
                    status = "retained"
                    passed += 1
                entries.append(
                    dict(
                        **tag,
                        frame=i,
                        rms_nm=dist[i],
                        status=status,
                        shared_at_entry=contacts_string(pairs, flips[i]),
                        retained_pairs=contacts_string(pairs, keep) if status == "retained" else "",
                    )
                )
            r = dict(
                **tag,
                initial_inside=int(hit[0]),
                closest_nm=dist.min(),
                hits=hit.sum(),
                entries=len(times),
                retained=passed,
                censored=unknown,
            )
            starts.append(r)
            by_rep.append(r)
    for mode in ("contacts", "joint"):
        chunk = [r for r in starts if r["mode"] == mode]
        by_start.append(
            dict(
                record=c["record_id"],
                mode=mode,
                closest_nm=min(r["closest_nm"] for r in chunk),
                entries=sum(r["entries"] for r in chunk),
                retained=sum(r["retained"] for r in chunk),
                replicas=sum(r["retained"] > 0 for r in chunk),
                censored=sum(r["censored"] for r in chunk),
                decision="unresolved",
            )
        )
save("b2_starts", by_start)
save("b2_replicas", by_rep)
save("b2_entries", entries)
