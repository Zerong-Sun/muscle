"""Post-freeze replication and cost sensitivity. Same branch, pair IDs and direction."""

import csv
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
from common import DESIGN, HERE, check, digest, read, table
from shortlist import changes, interior
from survival import contacts_string, displacement, group


def replicated(base, original, replicas, step):
    pairs = interior(base)
    end = step // DESIGN["sample_stride"]
    tail = DESIGN["tail_frames"]
    used = np.concatenate([original] + [v[end - tail : end] for v in replicas])
    keep = changes(used, base, pairs, DESIGN["margin_nm"]).all(0)
    ok = group(base, used, pairs, keep)
    rms, shift = displacement(base, used)
    return dict(
        same_group=int(ok),
        common_pairs=int(keep.sum()),
        pair_ids=contacts_string(pairs, keep),
        large=int(ok and shift.min() > DESIGN["min_large_ca_nm"]),
        min_rmsd_nm=float(rms.min()),
        min_max_shift_nm=float(shift.min()),
    )


def rows(root, name):
    with (root / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def follow(root, dest):
    c = root / "challenge"
    check(c / "locked.json")
    plan = read(c / "plan.json")
    if digest(root / "selections.csv") != plan["source"]:
        prior = root / "history/score-v0"
        assert digest(prior / "selections.csv") == plan["source"]
        assert [r for r in rows(prior, "selections") if r["steps"] == "100"] == [
            r for r in rows(root, "selections") if r["steps"] == "100"
        ]
    cases, attempts = [], []
    for k, case in enumerate(plan["branches"]):
        n = case["domain"]
        path = root / f"{n}_{case['seed']}_{case['pool']}"
        with np.load(HERE / "inputs" / f"{n}.npz") as data:
            ca = data["ca"]
            base = data["x0"][ca]
        i = case["id"]
        with np.load(path / "pool.npz") as pool, np.load(path / f"md_{i:02d}.npz") as z:
            placed_hash = sha256(z["placed"].tobytes()).hexdigest()
            orig = np.concatenate(([pool["ca_xyz"][i], z["placed"][ca]], z["ca_xyz"][2:5]))
        rec = dict(
            case,
            placed_sha256=placed_hash,
            policies=" ".join(case["policies"]),
            method=read(path / "picks.json")["info"][i]["method"],
        )
        replicas = []
        for rep in range(1, plan["replicas"] + 1):
            p = c / f"case_{k:03d}_{rep}"
            meta = read(p.with_suffix(".json"))
            attempts.append(dict(**rec, **meta))
            if not meta["error"]:
                with np.load(p.with_suffix(".npz")) as npz:
                    replicas.append(npz["ca_xyz"])
        for step in plan["windows"]:
            ok = len(replicas) == plan["replicas"]
            values = replicated(base, orig, replicas, step) if ok else dict(same_group=0, large=0)
            cases.append(
                dict(
                    index=k,
                    **rec,
                    step=step,
                    ps=step * DESIGN["dt_ps"],
                    error=int(not ok),
                    **values,
                )
            )
    table(dest / "restarts.csv", attempts)
    table(dest / "replicated.csv", cases)
    summary = []
    for pool in DESIGN["pools"]:
        for policy in ("union", "8R", "8E", "6R2E", "4R4E"):
            for step in plan["windows"]:
                subset = [
                    r
                    for r in cases
                    if r["pool"] == pool
                    and r["step"] == step
                    and (policy == "union" or policy in r["policies"].split())
                ]
                summary.append(
                    dict(
                        pool=pool,
                        policy=policy,
                        step=step,
                        survivors=len(subset),
                        unique_starts=len({r["placed_sha256"] for r in subset}),
                        unique_repeated=len(
                            {r["placed_sha256"] for r in subset if r["same_group"]}
                        ),
                        repeated=sum(x["same_group"] for x in subset),
                        large=sum(x["large"] for x in subset),
                        domains=len({x["domain"] for x in subset if x["same_group"]}),
                    )
                )
    table(dest / "replication.csv", summary)


def budgets(root, dest):
    """Common elapsed-time grid across all arms, including a history-cold replay."""
    slots = rows(root, "selections")
    result = []
    for c in rows(root, "costs"):
        keys = {k: c[k] for k in ("domain", "pool", "policy", "seed")}
        sel = [s for s in slots if all(s[k] == v for k, v in keys.items())]
        prior = float(c["extra_history_s"])
        for cap in (6, 8, 10, 12, 15, 20, 60, 100, 150):
            sub = [s for s in sel if float(s["cumulative_s"]) + prior <= cap]
            result.append(
                dict(
                    **keys,
                    cap_s=cap,
                    slots=len(sub),
                    full=int(len(sub) == len(sel)),
                    retained=sum(int(s["kept_group"]) for s in sub),
                    large=sum(int(s["large_kept_group"]) for s in sub),
                )
            )
    table(dest / "budget.csv", result)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    budgets(root, root)
    follow(root, root)
