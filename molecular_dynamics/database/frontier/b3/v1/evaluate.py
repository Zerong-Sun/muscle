"""Offline B3 scoring. Predictions are inert arrays, never executable callbacks."""

import argparse
import importlib
import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np
from model import MIN_A, Geometry
from policy import ARMS, GRID
from readback import decode, nominations, verify
from search import HERE, digest, table


def rate(k, n):
    if not n:
        return None
    return k / n


def interval(k, n):
    z = 1.95996398454
    diff = z * math.sqrt(k * (1 - k / n) + z * z / 4)
    center, scale = k + z * z / 2, n + z * z
    return max(0, (center - diff) / scale), min(1, (center + diff) / scale)


def qualify(panel, key, judge):
    a = np.load(panel / "public" / f"{key}.npy")
    b = np.load(panel / "sealed" / f"{key}.npy")
    kind, matches, _ = judge(key, np.stack([a, b]))
    legal, retained, changes, dist = Geometry(a).features(b)
    return dict(
        case=key,
        kind=kind,
        A_match=int(matches[0]),
        B_match=int(matches[1]),
        rmsd_AB_nm=dist,
        contacts_changed=changes,
        retained=retained,
        legal=legal,
        exact_B_eligible=int(legal and retained >= 0.7 and changes >= 3 and dist >= MIN_A),
    )


def evaluate(job, rounds, pack, judge):
    a, xyz, nodes, pool, chosen, feats = pack
    case = rounds[0]["case"]
    kind, mask, err = judge(case, xyz.reshape(-1, *a.shape))
    positive = kind == "positive"
    # A control match means "near the starting state", never a new discovery.
    hits = mask.reshape(xyz.shape[:2]) & positive
    errors = err.reshape(hits.shape)
    tail_hits = hits[:, -3:].all(axis=1)
    explorations = [i for i in range(len(nodes)) if i % 8 < 4]
    pre = dict(run=job, case=case, kind=kind, arm=rounds[0]["arm"], seed=rounds[0]["seed"])
    offered, good, kept = [0] * 3
    raw_min = None
    if len(pool):
        _, raw, errs = judge(case, pool)
        valid = (feats[:, 0] > 0) & (feats[:, 1] >= 0.70) & (feats[:, 3] <= 0.60)
        raw = raw & positive
        offered, good, kept = raw.sum(), raw[valid].sum(), raw[chosen[chosen >= 0]].sum()
        raw_min = errs.min()

    records = []
    for k, pair, other in nominations(nodes, xyz):
        passed = [nodes[p]["gate"] == "pass" for p in pair]
        survived = all(passed)
        repeated = survived and bool(other)
        local_round = max(k, min(other)) // 8 + 1 if repeated else None
        matched = survived and tail_hits[[k] + pair].all()
        matched_others = [j for j in other if tail_hits[j]]
        confirmed = bool(matched and matched_others)
        hit_round = max(k, min(matched_others)) // 8 + 1 if confirmed else None
        if not survived:
            status = "rejected"
        elif confirmed:
            status = "confirmed"
        elif repeated and kind == "control":
            status = "control_alert"
        elif not matched:
            status = "unassigned"
        else:
            status = "missing_independent_root"
        records.append(
            dict(
                **pre,
                node=k,
                root=nodes[k]["root"],
                round=k // 8 + 1,
                ca_error_nm=errors[k, -1],
                tail_match=int(tail_hits[k]),
                launch1=pair[0],
                launch2=pair[1],
                gate1=nodes[pair[0]]["gate"],
                gate2=nodes[pair[1]]["gate"],
                pass_count=sum(passed),
                both=int(survived),
                matched_after_launch=int(matched),
                other_nodes=" ".join(map(str, other)),
                local_round=local_round,
                hit_round=hit_round,
                status=status,
                valid_population=False,
                valid_force=False,
                valid_time=False,
            )
        )
    first = min((r["hit_round"] for r in records if r["hit_round"]), default=None)
    alert = min((r["local_round"] for r in records if r["status"] == "control_alert"), default=None)
    hit = rounds[first - 1] if first else {}
    total = rounds[-1]
    passed = sum(row["both"] for row in records)
    result = dict(
        **pre,
        raw_n=len(pool),
        raw_match=offered,
        valid_raw_match=good,
        selected_match=kept,
        closest_raw_nm=raw_min,
        closest_explore_nm=errors[explorations].min(),
        geometric_frames=hits[explorations].sum(),
        geometric_tails=tail_hits[explorations].sum(),
        eligible=sum(nodes[i]["gate"] == "pass" for i in explorations),
        nominated=len(records),
        nominated_match=sum(r["tail_match"] for r in records),
        passed_launches=sum(r["pass_count"] for r in records),
        both_pass=passed,
        rejected=len(records) - passed,
        reject_fraction=rate(len(records) - passed, len(records)),
        independent_repeat=sum(bool(r["local_round"]) for r in records),
        unassigned=sum(r["status"] == "unassigned" for r in records),
        confirmed=int(bool(first)) if positive else None,
        alert=int(bool(alert)) if kind == "control" else None,
        first_round=first,
        first_steps=hit.get("steps"),
        first_cpu_s=hit.get("cpu_s"),
        first_wall_s=hit.get("wall_s"),
        censored=int(not first) if positive else None,
        exposure_steps=total["steps"],
        cpu_s=total["cpu_s"],
        wall_s=total["wall_s"],
    )
    result["new_outside_pool"] = (
        int(not offered and bool(first)) if positive and len(pool) else None
    )
    budgets = []
    for units, limit in [("steps", int(h["steps"])) for h in rounds] + [("cpu_s", b) for b in GRID]:
        n = sum(float(h[units]) <= limit for h in rounds)
        budgets.append(
            dict(
                **pre,
                basis=units,
                limit=limit,
                rounds=n,
                confirmed=int(first is not None and first <= n) if positive else None,
                alert=int(alert is not None and alert <= n) if kind == "control" else None,
                nominations=sum(r["round"] <= n for r in records),
                both_pass=sum(r["both"] for r in records if r["round"] <= n),
            )
        )
    return result, records, budgets


def summaries(rows):
    for case, arm in product(sorted({r["case"] for r in rows}), ARMS):
        items = [r for r in rows if r["case"] == case and r["arm"] == arm]
        kind = items[0]["kind"]
        measures = {
            k: sum(r[k] for r in items)
            for k in (
                "raw_match",
                "valid_raw_match",
                "selected_match",
                "geometric_frames",
                "geometric_tails",
                "eligible",
                "nominated",
                "nominated_match",
                "passed_launches",
                "both_pass",
                "rejected",
                "independent_repeat",
                "unassigned",
            )
        }
        metric = "confirmed" if kind == "positive" else "alert"
        k, n = sum(r[metric] for r in items), len(items)
        low, high = interval(k, n)
        yield dict(
            case=case,
            kind=kind,
            arm=arm,
            seeds=n,
            metric=metric,
            count=k,
            rate=k / n,
            low95=low,
            high95=high,
            **measures,
            reject_fraction=rate(measures["rejected"], measures["nominated"]),
            closest_nm=min(r["closest_explore_nm"] for r in items),
            median_cpu_s=float(np.median([float(r["cpu_s"]) for r in items])),
        )


def score(run, panel, out, receipt, seal):
    tick, start = time.perf_counter(), time.process_time()
    stages = verify(run, panel / "public", receipt)
    if digest(panel / "seal.sha256") != seal:
        raise ValueError("wrong panel seal")
    for line in (panel / "seal.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if digest(panel / name) != expected:
            raise ValueError("changed panel")
    judge = importlib.import_module(panel.name + ".judge").judge
    checks = [
        qualify(panel, case, judge) for case in sorted({s[0]["case"] for s in stages.values()})
    ]
    outcomes, confirmations, curves = [], [], []
    for job, rounds in stages.items():
        pack = decode(run, panel / "public", rounds)
        result, rows, budgets = evaluate(job, rounds, pack, judge)
        outcomes.append(result)
        confirmations.extend(rows)
        curves.extend(budgets)
    out.mkdir(parents=True, exist_ok=False)
    table(out / "reference_gate.csv", checks)
    table(out / "discoveries.csv", outcomes)
    table(out / "validation.csv", confirmations)
    table(out / "budget.csv", curves)
    table(out / "summary.csv", list(summaries(outcomes)))
    audit = dict(
        receipt=receipt,
        seal=seal,
        wall_s=time.perf_counter() - tick,
        cpu_s=time.process_time() - start,
        code={f: digest(HERE / f) for f in ("evaluate.py", "readback.py")},
        tables={p.name: digest(p) for p in sorted(out.glob("*.csv"))},
    )
    (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("run", type=Path)
    p.add_argument("panel", choices=["panel", "replication"])
    p.add_argument("out", type=Path)
    p.add_argument("receipt")
    p.add_argument("seal")
    args = p.parse_args()
    score(args.run, HERE / args.panel, args.out, args.receipt, args.seal)
