"""Retrospective cross-seed support. Never counts shared direct/hybrid pools twice."""

import sys
from collections import defaultdict

import numpy as np
from records import ROOT, read, save, sha

sys.path.insert(0, str(ROOT / "b3/v4/audit"))
import audit as au
import details as dt
from extension import CASES, PANELS, D

sources = ("development/r02", "extension/r02", "released/r01")
raw = [r for s in sources for r in read(D / s / "pairs.csv")]
check = {(r["run"], r["node"], r["other"]): r for r in read(D / "extension/r02/contacts.csv")}
results, support, contrasts = [], [], []
for panel, case in CASES.items():
    batch = au.RUNS / PANELS[panel] / (panel + "-shear")
    base = au.stage.PANELS[panel]
    b = np.load(base / "sealed" / (case + ".npy"))
    runs = defaultdict(list)
    for r in read(batch / "rounds.csv"):
        if r["case"] == case and r["arm"] in ("direct", "hybrid"):
            assert sha(batch / "predictions" / r["path"]) == r["sha256"]
            runs[r["run"]].append(r)
    assert len(runs) == 12
    cache, pools = {}, {}
    for run, rounds in runs.items():
        a, x, n, pool, chosen, _ = au.decode(batch, base / "public", rounds)
        seed = run.split("_")[1]
        assert pools.setdefault(seed, pool.tobytes()) == pool.tobytes()
        cache[run] = (x, n)
    delta = dt.square(a[None], b)[0]
    moving = delta >= 0.15**2
    i, j = np.array(np.triu_indices(len(a) - 6, 4)) + 3
    d0 = au.norm(a[i] - a[j])
    target = dt.changes(b[None], i, j, d0)[0]
    samples = []
    for p in raw:
        run = p["run"]
        if p["batch"] != batch.name or run not in runs:
            continue
        x, n = cache[run]
        nodes = [int(p[k]) for k in ("node", "launch1", "launch2", "other")]
        assert au.witness(nodes[0], nodes[-1], n, x)
        assert all(n[k]["gate"] == "pass" for k in nodes)
        z = x[nodes, -3:].reshape(-1, *a.shape)
        held = dt.changes(z, i, j, d0).all(0)
        row = dict(
            case=case,
            seed=run.split("_")[1],
            run=run,
            node=nodes[0],
            other=nodes[-1],
            retained=int(held.sum()),
            shared_B=int((held & target).sum()),
            matched=int(p["all_match"]),
        )
        assert row["retained"] == int(check[run, p["node"], p["other"]]["shared_12"])
        positive = p["kind"] == "positive"
        if positive:
            ra, rb, ratio, match = dt.metrics(z, a, b, moving, delta[moving].mean())
            assert match.all() == bool(row["matched"])
        for k, role in enumerate(("nominee", "check1", "check2", "witness")):
            ix = slice(3 * k, 3 * k + 3)
            row[role + "_max_nm"] = float(rb[ix].max()) if positive else None
            row[role + "_pass"] = int(match[ix].all()) if positive else None
        row["bad_distance_frames"] = int((rb > 0.14).sum()) if positive else None
        row["bad_moving_frames"] = int((ratio > 0.60).sum()) if positive else None
        row["not_closer_frames"] = int((rb >= ra).sum()) if positive else None
        samples.append((row, x[nodes[0], -1], held))
        results.append(row)
    for view in ("all", "scored"):
        subset = [s for s in samples if view == "all" or s[0]["matched"] or case == "a05"]
        for seed in sorted(pools):
            own = [s for s in subset if s[0]["seed"] == seed]
            foreign = [s for s in subset if s[0]["seed"] != seed]
            neighbors, identical = set(), set()
            distances = []
            for _, center, held in own:
                if not foreign:
                    continue
                dist = au.rms(np.stack([p[1] for p in foreign]), center)
                distances.append(float(dist.min()))
                for idx in np.flatnonzero(dist <= 0.10):
                    o, _, shared = foreign[idx]
                    neighbors.add(o["seed"])
                    if (held & shared).any():
                        identical.add(o["seed"])
            support.append(
                dict(
                    case=case,
                    view=view,
                    seed=seed,
                    pairs=len(own),
                    nearest_other_nm=min(distances, default=None),
                    neighbors=" ".join(sorted(neighbors)),
                    shared_contact_neighbors=" ".join(sorted(identical)),
                )
            )
        part = support[-6:]
        contrasts.append(
            dict(
                case=case,
                view=view,
                pairs=len(subset),
                seeds=sum(r["pairs"] > 0 for r in part),
                near=sum(bool(r["neighbors"]) for r in part),
                common=sum(bool(r["shared_contact_neighbors"]) for r in part),
            )
        )
assert len(results) == len(check)
save("b3_pairs", results)
save("b3_seeds", support)
save("b3_contrast", contrasts)
