# ruff: noqa: E402
"""Replay every arm, then enumerate the precommitted finite-population designs."""

from time import perf_counter as now

START = now()

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import run24 as r

sys.path[:0] = [str(r.HERE.parent / v) for v in ("v18", "v11", "v15", "v16")]
import collective
import kernel15
import study18 as scorer
from backbone18 import Chain
from score16 import first_pass

FIELDS = ("local", "pass_1185", "pass_1155")
ARMS = ("deep", "direct")


def same(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k, v in x.items():
            same(v, y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            same(a, b)
    elif isinstance(x, float):
        assert np.isclose(x, y, atol=1.0e-11, rtol=1.0e-9)
    else:
        assert x == y


def check_trace(trace, ledger):
    assert trace.shape == (64, 9) and np.isfinite(trace).all()
    i, j, ei, ej, q, rev, loga, u, take = trace.T
    assert i[0] == 0 and (q > 0).all() and (rev > 0).all()
    correct = np.minimum(0, (ei - ej) / kernel15.RT + np.log(rev) - np.log(q))
    np.testing.assert_allclose(loga, correct, atol=1e-10, rtol=0)
    np.testing.assert_array_equal(u, np.random.default_rng(ledger["seed"]).random((64, 2))[:, 1])
    np.testing.assert_array_equal(take, u < np.exp(correct))
    after = np.where(take, j, i)
    np.testing.assert_array_equal(i[1:], after[:-1])
    np.testing.assert_array_equal(ei[1:], np.where(take, ej, ei)[:-1])
    assert after[-1] == ledger["angle"]
    assert ledger["calls"] == len(set(j) | set(kernel15.PILOT))


def arm_data(out, name, plan, c):
    part, arm = name.split("-")
    root = out / name
    log = r.read(root / (arm + ".json"))
    alloc = r.read(root / "allocation.json")
    assert log["openmm"] == "8.6.1" and log["props"]["Threads"] == "2"
    assert log["decision"] == r.digest(root / "allocation.json")
    assert log["trajectories"] == r.digest(root / (arm + ".npz"))
    assert alloc["correction"] == r.digest(root / "correction.npz")
    assert alloc["plan"] == r.digest(out / "plan.json")
    chosen = plan["draws"]["balanced"]["selected"]
    ids = [i for i in range(16) if (i in chosen) == (part == "chosen")]
    assert ids == alloc["attempts"] and alloc["records"] == [dict(id=i, p=0.5) for i in ids]
    with np.load(root / "correction.npz") as f:
        if arm == "direct":
            assert not log["ledger"]
            source = {i: f["reference"] for i in ids}
        else:
            source = {}
            assert f["ids"].tolist() == [i for i in ids if i in plan["valid"]]
            for i, y, trace, entry in zip(
                f["ids"], f["starts"], f["logs"], log["ledger"], strict=True
            ):
                assert entry["id"] == i and entry["seed"] == r.seed(i, 0, 0)
                check_trace(trace, entry)
                check = c.check(y)
                same(check, {k: entry[k] for k in check})
                if check["ok"]:
                    source[int(i)] = y
    assert list(source) == alloc["selected"]
    with np.load(root / (arm + ".npz")) as f:
        data = dict(f)
    assert all(np.isfinite(x).all() for x in data.values())
    assert data["ids"].tolist() == list(source)
    x = data["paths"]
    assert x.shape == (len(source) * 2, 11, 56, 3)
    assert data["thermo"].shape == (len(x), 11, 2)
    np.testing.assert_array_equal(x[:, -1], data["ends"][:, c.ca])
    estimates, summary = scorer.score(root, arm)
    same(dict(rows=estimates, summary=summary), r.read(root / "score.json"))
    lookup = {z["id"]: z for z in estimates}
    states = collective.states(x)
    segs = []
    assert len(log["shots"]) == len(x)
    for k, shot in enumerate(log["shots"]):
        i, j = list(source)[k // 2], k % 2 + 1
        assert (shot["id"], shot["phase"]) == (i, j)
        assert (shot["velocity"], shot["noise"]) == (r.seed(i, j, 0), r.seed(i, j, 1))
        assert shot["elapsed_s"] > 0
        np.testing.assert_allclose(x[k, 0], source[i][c.ca], atol=1.0e-5, rtol=0)
        segs.append(
            dict(
                arm=arm,
                part=part,
                **shot,
                **first_pass(states[k]),
                temperature_K=data["thermo"][k, -1, 1],
                energy_kj_mol=data["thermo"][k, -1, 0],
            )
        )
    records = []
    for i in ids:
        line = next((z for z in log["ledger"] if z["id"] == i), {})
        rec = lookup.get(i, {})
        a = dict(
            id=i,
            source=i // 4,
            strength=i % 4,
            arm=arm,
            part=part,
            raw_valid=int(arm == "direct" or i in plan["valid"]),
            ran=int(i in source),
            relax_s=line.get("relax_s", 0.0),
            mh_s=line.get("mh_s", 0.0),
            gate_s=line.get("gate_s", 0.0),
            propagation_s=sum(s["elapsed_s"] for s in segs if s["id"] == i),
        )
        a["variable_s"] = sum(a[k] for k in ("relax_s", "mh_s", "gate_s", "propagation_s"))
        a.update({f: int(rec.get(f, 0)) for f in FIELDS})
        a.update(
            {
                k: rec.get(k, "")
                for k in ("heavy_ok", "backbone_ok", "min_native", "min_1185", "min_1155")
            }
        )
        records.append(a)
    return data, records, segs, log


def exact(mask, y, draw):
    n = mask @ np.asarray(y, float)
    p = mask.mean(0)
    assert np.all(p == 0.5)
    estimates = mask @ (np.asarray(y) / p) / 16
    np.testing.assert_allclose(estimates.mean(), np.mean(y), atol=1e-12)
    return dict(
        found=int(n[draw]),
        estimate=float(estimates[draw]),
        expected_count=float(n.mean()),
        pool_rate=float(np.mean(y)),
        variance=float(estimates.var()),
        zero_probability=float((n == 0).mean()),
        histogram=np.bincount(n.astype(int), minlength=9).tolist(),
    )


def budget_prefix(budget, batches):
    spent = 0.0
    selected = []
    for total, records in batches:
        fixed = total - sum(a["propagation_s"] for a in records)
        assert fixed >= 0
        for j, a in enumerate(records):
            next_s = spent + (fixed if j == 0 else 0) + a["propagation_s"]
            if next_s > budget + 1.0e-10:
                return selected, spent
            selected.append(a["id"])
            spent = next_s
    return selected, spent


def results(out):
    plan = r.plan()
    assert r.read(out / "plan.json") == plan
    meta = r.read(r.POOL / "pool.json")
    t = r.read(out / "measured.json")
    c = Chain()
    arms = {n: arm_data(out, n, plan, c) for n in r.JOBS}
    assert len({log["system"] for _, _, _, log in arms.values()}) == 1
    assert r.digest(out / "chosen-direct/correction.npz") == r.digest(
        out / "extra-direct/correction.npz"
    )
    segs = [s for _, _, segments, _ in arms.values() for s in segments]
    data = {}
    rows = {}
    for arm in ARMS:
        batches = [arms[p + "-" + arm] for p in ("chosen", "extra")]
        rows[arm] = sorted(batches[0][1] + batches[1][1], key=lambda z: z["id"])
        ids = np.concatenate([b[0]["ids"] for b in batches])
        order = np.argsort(ids)
        paths = np.concatenate([b[0]["paths"] for b in batches])
        data[arm] = dict(
            ids=ids[order], paths=paths.reshape(-1, 2, 11, 56, 3)[order].reshape(-1, 11, 56, 3)
        )
    costs = {}
    for n, (_, records, _, log) in arms.items():
        ledger = {
            k: sum(a[k] for a in records) for k in ("relax_s", "mh_s", "gate_s", "propagation_s")
        }
        ledger["relax_s"] += log["direct_relax_s"]
        fixed = t["md_" + n] - sum(ledger.values())
        assert fixed > 0
        costs[n] = dict(
            **ledger,
            overhead_s=fixed,
            score_s=t["score_" + n],
            total_s=t["md_" + n] + t["score_" + n],
        )
    joint = meta["total_s"] + t["freeze"] + costs["chosen-deep"]["total_s"]
    batches = [(costs[n]["total_s"], arms[n][1]) for n in ("chosen-direct", "extra-direct")]
    prefix, spent = budget_prefix(joint, batches)
    matched = [a["id"] for a in rows["deep"] if a["ran"]]
    actual = dict(
        v22_s=meta["total_s"],
        freeze_s=t["freeze"],
        joint_s=joint,
        direct_s=costs["chosen-direct"]["total_s"],
        all_s=meta["total_s"] + t["total_s"],
        stages=costs,
        prefix_direct=dict(
            ids=prefix,
            spent_s=spent,
            unused_s=joint - spent,
            **{f: sum(rows["direct"][i][f] for i in prefix) for f in FIELDS},
        ),
    )
    assert (
        actual["all_s"]
        >= actual["joint_s"]
        + actual["direct_s"]
        + sum(costs[k]["total_s"] for k in ("extra-direct", "extra-deep"))
        - 1.0e-9
    )
    variable = np.array([a["variable_s"] for a in rows["deep"]])
    fixed = joint - sum(a["variable_s"] for a in arms["chosen-deep"][1])
    designs = {}
    for mode, m in r.designs().items():
        draw = plan["draws"][mode]["draw"]
        prices = fixed + m @ variable
        designs[mode] = dict(
            realized_s=float(prices[draw]),
            expected_s=float(prices.mean()),
            minimum_s=float(prices.min()),
            maximum_s=float(prices.max()),
            metrics={f: exact(m, [a[f] for a in rows["deep"]], draw) for f in FIELDS},
        )
    assert np.isclose(designs["balanced"]["realized_s"], joint)
    primary = [d["metrics"]["pass_1155"] for d in designs.values()]
    improve = bool(
        0 < primary[0]["pool_rate"] < 1
        and all(
            primary[0]["variance"] < d["variance"]
            and primary[0]["zero_probability"] <= d["zero_probability"]
            for d in primary[1:]
        )
    )
    matched_counts = {
        arm: {f: sum(rows[arm][i][f] for i in matched) for f in FIELDS} for arm in ARMS
    }
    decision = dict(
        matched_ids=matched,
        counts_on_matched=matched_counts,
        balanced_improves=improve,
        speed_identified=False,
        designs=designs,
    )
    return data, rows["deep"] + rows["direct"], segs, actual, decision


def exported(out):
    included = [out / "plan.json", out / "measured.json", *(out / (k + ".npz") for k in ARMS)]
    for n in r.JOBS:
        included.extend((out / n).glob("*"))
    included.extend(
        out / f for f in ("costs.json", "comparison.json", "candidates.csv", "segments.csv")
    )
    return {str(p.relative_to(out)): r.digest(p) for p in sorted(included)}


def main(out, check):
    if check:
        manifest = r.read(out / "manifest.json")
        assert exported(out) == manifest["files"]
    data, candidates, segments, costs, comparison = results(out)
    for arm, blob in data.items():
        path = out / (arm + ".npz")
        if check:
            with np.load(path) as old:
                for k, v in blob.items():
                    np.testing.assert_array_equal(v, old[k])
        else:
            if path.exists():
                raise FileExistsError(path)
            np.savez_compressed(path, **blob)
    for name, records in (("candidates", candidates), ("segments", segments)):
        path = out / (name + ".csv")
        if check:
            with path.open() as f:
                for old, row in zip(csv.DictReader(f), records, strict=True):
                    assert old.keys() == row.keys()
                    for k, v in row.items():
                        if isinstance(v, (float, np.floating)):
                            same(float(v), float(old[k]))
                        else:
                            assert str(v) == old[k]
        else:
            with path.open("x") as f:
                w = csv.DictWriter(f, records[0], lineterminator="\n")
                w.writeheader()
                w.writerows(records)
    for name, info in (("costs", costs), ("comparison", comparison)):
        path = out / (name + ".json")
        if check:
            same(info, r.read(path))
        else:
            r.save(path, info)
    if not check:
        files = exported(out)
        audit_s = now() - START
        r.save(
            out / "manifest.json",
            dict(files=files, audit_s=audit_s, inclusive_s=costs["all_s"] + audit_s),
        )
    print("V24 verified" if check else "V24 archived")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=r.HERE / "results")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    main(args.root, args.check)
