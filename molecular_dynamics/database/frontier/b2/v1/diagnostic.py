"""Descriptive checks after replication. No tuning or new nominations."""

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from common import DESIGN, HERE, table
from evaluate_b2 import sample_slot
from shortlist import changes, interior
from survival import group
from validate_b2 import rows


def diagnose(root, dest):
    detail = defaultdict(list)
    frames = {}
    for s in rows(root, "selections"):
        n, seed, pool = str(s["domain"]), int(s["seed"]), s["pool"]
        i = int(s["id"])
        key = (n, seed, pool, i, int(s["steps"]))
        if key not in frames:
            folder = root / f"{n}_{seed}_{pool}"
            with np.load(HERE / "inputs" / f"{n}.npz") as data:
                ca = data["ca"]
                base = data["x0"][ca]
            pairs = interior(base)
            with np.load(folder / "pool.npz") as data, np.load(folder / f"md_{i:02d}.npz") as path:
                last = sample_slot(path["ca_xyz"], int(s["steps"]))[-3:]
                z = np.concatenate(([data["ca_xyz"][i], path["placed"][ca]], last))
            frames[key] = [
                int(group(base, z, pairs, changes(z, base, pairs, m).all(0)))
                for m in (0.0, 0.03, 0.05)
            ]
        a, b, c = frames[key]
        assert a >= b >= c and b == int(s["kept_group"])
        detail[pool, s["policy"], n, seed].append([a, b, c, b * int(s["within_cap"])])
    result = []
    for (pool, policy, n, seed), values in sorted(detail.items()):
        a, b, c, d = np.sum(values, axis=0)
        result.append(
            dict(
                pool=pool,
                policy=policy,
                domain=n,
                seed=seed,
                slots=len(values),
                no_margin=a,
                margin_003=b,
                margin_005=c,
                at_cap=d,
            )
        )
    table(dest / "margins.csv", result)
    groups = []
    for pool, policy in sorted({k[:2] for k in detail}):
        metrics = {}
        for name in ("no_margin", "margin_003", "margin_005", "at_cap"):
            metrics[name] = sum(
                r[name] for r in result if r["pool"] == pool and r["policy"] == policy
            )
        for n in DESIGN["domains"]:
            items = [
                r for r in result if (r["pool"], r["policy"], r["domain"]) == (pool, policy, n)
            ]
            kept = [int(r["margin_003"]) for r in items]
            groups.append(
                dict(
                    domain=n,
                    pool=pool,
                    policy=policy,
                    min_seed=min(kept),
                    max_seed=max(kept),
                    kept=sum(kept),
                    slots=sum(v["slots"] for v in items),
                    **{k: sum(v[k] for v in items) for k in ("no_margin", "margin_005", "at_cap")},
                )
            )
        print(pool, policy, metrics)
    table(dest / "yield_by_domain.csv", groups)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    diagnose(root, root)
