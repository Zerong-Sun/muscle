"""Offline archive audit. No search, propagation or generation.
Default mode accesses only the specified, previously scored development panels.
"""

import argparse
import csv
import hashlib
import importlib.util
import json
import re
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HOME = HERE.parent
OLD = HOME.parent / "v1"
RUNS = HOME / "results/2026-12-30"
DEV = {"domains", "experimental", "heldout", "trajectory"}
ARMS = ("restart", "frontier", "reap_like", "direct", "hybrid")
sys.path[:0] = [str(HOME), str(OLD)]
import stage  # noqa: E402
from model import Geometry, align, norm, rms  # noqa: E402
from readback import decode, read  # noqa: E402
from search import launches  # noqa: E402


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    return json.loads(p.read_text())


def batches(mode, names):
    if mode == "development":
        jobs = names or ["domains-reach", "domains-joint"]
        for name in jobs:
            assert re.fullmatch(r"[a-z]+-[a-z][a-z0-9_]*", name) and name.split("-")[0] in DEV
        assert len(jobs) == len(set(jobs))
        return [RUNS / mode / name for name in jobs]
    assert mode == "released" and not names
    root = RUNS / "blind"
    receipt = load(root / "receipts.json")
    assert receipt["protocol"] == sha(HOME / "protocol.json")
    protocol = load(HOME / "protocol.json")
    methods = protocol["methods"]
    assert len(methods) == len(set(methods)) and "selective" in methods
    assert protocol["primary"] in set(methods) - {"selective", "base"}
    assert all(re.fullmatch("[a-z][a-z0-9_]*", m) for m in methods)
    assert receipt["panels"] == protocol["panels"] and set(protocol["panels"]) == {
        "crystal",
        "replicas",
    }
    assert set(receipt["search"]) == {p + "-" + m for p in protocol["panels"] for m in methods}
    for name, digest in receipt["search"].items():
        assert sha(root / name / "freeze.json") == digest
        assert (root / name / "scores/audit.json").is_file()
    for p, digest in protocol["panels"].items():
        assert sha(stage.PANELS[p] / "seal.sha256") == digest
    for name, digest in protocol["files"].items():
        assert sha(HOME / name) == digest, name
    return [root / name for name in receipt["search"]]


def verify(batch, panel, method):
    path = stage.PANELS[panel]
    lock = load(batch / "freeze.json")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        stage.make(Path(tmp), method)
        assert lock["code"] == {k: sha(Path(tmp) / k) for k in stage.FILES}
        old = (OLD / "policy.py").read_text()
        expected = old
        if method != "base":
            src = (HOME.parent / "v3" if method == "selective" else HOME) / method / "generator.py"
            expected = (
                old[: old.index("def proposals(")]
                + src.read_text()
                + "\n\n"
                + old[old.index("def select(") :]
            )
        assert (Path(tmp) / "policy.py").read_text() == expected
        assert all(lock["code"][k] == sha(OLD / k) for k in set(stage.FILES) - {"policy.py"})
    assert lock["inputs"] == {p.name: sha(p) for p in (path / "public").glob("*.npy")}
    for name in ["costs.csv", "segments.csv", "rounds.csv"]:
        assert sha(batch / name) == lock["tables"][name]
    score = load(batch / "scores/audit.json")
    assert score["receipt"] == sha(batch / "freeze.json") and score["seal"] == sha(
        path / "seal.sha256"
    )
    for line in (path / "seal.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if name == "judge.py" or name.endswith(".npy"):
            assert sha(path / name) == digest
    for name, digest in score["code"].items():
        assert sha(OLD / name) == digest
    for name, digest in score["tables"].items():
        assert sha(batch / "scores" / name) == digest
    spec = importlib.util.spec_from_file_location("judge_" + panel, path / "judge.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return lock, module.judge


def selected(pool, features):
    ok, ret, _, rad = features.T
    valid = np.flatnonzero((ok > 0) & (ret >= 0.7) & (rad <= 0.6))
    if not len(valid):
        return [-1] * 8
    x = pool[valid, 3:-3].astype(float).reshape(len(valid), -1)
    gram = x @ x.T
    d = gram.diagonal()[:, None] + gram.diagonal() - 2 * gram
    best = np.full(len(valid), np.inf)
    indices = []
    for t in range(min(8, len(valid))):
        objective = np.minimum(best, d).sum(axis=1) if t < 6 else -best
        objective[indices] = np.inf
        i = int(objective.argmin())
        best = np.minimum(best, d[i])
        indices.append(i)
    return valid[indices].tolist() + [-1] * (8 - len(indices))


def witness(origin, other, nodes, xyz):
    return (
        other % 8 < 4
        and nodes[other]["gate"] == "pass"
        and nodes[origin]["root"] != nodes[other]["root"]
        and np.max(rms(xyz[other, -3:], xyz[origin, -1])) <= 0.10
    )


def tail_checks(g, x, n):
    """Recompute every tail. Triangle inequality skips only provably distant pairs."""
    a = g.a
    tail = x[:, -3:]
    y = tail.reshape(-1, *a.shape)
    excursion = norm(y - a).max(axis=0)
    i, j = g.core
    keep = g.native | ((g.d0 >= 0.83) & (g.d0 - excursion[i] - excursion[j] <= 0.770000001))
    native = g.native[keep]
    d = norm(y[:, i[keep]] - y[:, j[keep]])
    retained = (d[:, native] <= 0.95).mean(axis=-1)
    changed = ((native & (d >= 0.83)) | (~native & (d <= 0.77))).sum(axis=-1)
    i, j = g.long
    near = norm(a[i] - a[j]) - excursion[i] - excursion[j] <= 0.250000001
    bonds = norm(np.diff(y, axis=1))
    legal = (bonds.min(1) >= 0.27) & (bonds.max(1) <= 0.46)
    if near.any():
        legal &= (norm(y[:, i[near]] - y[:, j[near]]) > 0.25).all(axis=1)
    radius = rms(y, a)
    pose = norm(g.pose(tail[:, -1]) - g.pose0)
    repeated = (norm(np.diff(tail[:, :, 3:-3], axis=1)).max(axis=-1) < 1e-6).any(axis=-1)
    modes = g.modes.reshape(len(g.modes), -1)
    vectors = []
    for i, node in enumerate(n):
        parent = node["parent"]
        assert node["id"] == i and (-1 <= parent < i) and (parent < 0 or parent % 8 < 4)
        assert node["root"] == (i if parent < 0 else n[parent]["root"])
        end = 3 * i + 2
        indices = slice(end - 2, end + 1)
        assert node["contacts"] == changed[end]
        assert node["ok"] == bool(legal[end] and retained[end] >= 0.70)
        vec = modes @ (align(x[i, -1], a) - a).ravel()
        vectors.append(vec)
        assert np.allclose(
            [node["pose"], node["radius"], node["slow"]],
            [pose[i], radius[end], norm(vec)],
            atol=1e-10,
            rtol=1e-10,
        )
        ref = parent if node["source"] == "challenge" else i
        if not legal[indices].all():
            gate = "geometry"
        elif retained[indices].min() < 0.70:
            gate = "loss"
        elif repeated[i]:
            gate = "repeat"
        elif radius[indices].min() < 0.15:
            gate = "near_A"
        elif changed[indices].min() < 3:
            gate = "contacts"
        elif rms(tail[i], x[ref, -1]).max() > 0.10:
            gate = "drift"
        else:
            gate = "pass"
        assert gate == node["gate"], (i, gate, node)
    return vectors


def check_schedule(batch, rows, n, vectors, chosen):
    previous = []
    weights = np.ones(3) / 3
    plan = []
    for r, row in enumerate(rows):
        jobs = launches(row["arm"], previous, r, chosen, weights)
        assert len(jobs) == 4
        with np.load(batch / "predictions" / row["path"], allow_pickle=False) as archive:
            assert np.array_equal(archive["weights"], weights)
        t = 8 * r
        for o, (parent, source, proposal) in enumerate(jobs):
            rec = n[t + o]
            if source == "proposal" and proposal < 0:
                source = "fallback_A"
            assert (rec["parent"], rec["source"], rec["proposal"]) == (
                -1 if parent is None else parent["id"],
                source,
                proposal,
            )
            previous.append(dict(**rec, vector=vectors[t + o]))
        cand = sorted(
            [i for i in range(t, t + 4) if n[i]["gate"] == "pass"],
            key=lambda i: (-n[i]["contacts"], -n[i]["pose"]),
        )[:2]
        for j in range(2):
            checks = [t + 4 + 2 * j, t + 5 + 2 * j]
            if j >= len(cand):
                assert all(
                    (n[i]["source"], n[i]["parent"], n[i]["proposal"]) == ("calibration_A", -1, -1)
                    for i in checks
                )
                continue
            k = cand[j]
            assert all(
                (n[i]["source"], n[i]["parent"], n[i]["proposal"]) == ("challenge", k, -1)
                for i in checks
            )
            plan.append((k, checks))
    return plan


PAIR_COLUMNS = (
    "batch run kind node launch1 launch2 other root1 root2 index1 index2 "
    "start_rms_nm start1_center_nm start2_center_nm other_tail_max_nm "
    "both_inside close all_match round"
).split()


def review(batch, run, x, n, pool, a, judge, task, plan, score, records, pairs):
    kind, mask, _ = judge(task, x.reshape(-1, *a.shape))
    assert kind == score["kind"] and kind in ("positive", "control")
    hit = mask.reshape(32, 5)[:, -3:].all(axis=1) & (kind == "positive")
    both = repeated = 0
    first = []
    assert len(records) == len(plan)
    for (k, tests), row in zip(plan, records):
        assert [int(row[name]) for name in ("node", "launch1", "launch2")] == [k, *tests]
        assert [row["gate1"], row["gate2"]] == [n[i]["gate"] for i in tests]
        survived = all(n[i]["gate"] == "pass" for i in tests)
        both += int(survived)
        others = [i for i in range(32) if witness(k, i, n, x)]
        assert not witness(k, k, n, x) and not witness(k, tests[0], n, x)
        assert others == list(map(int, row["other_nodes"].split()))
        assert int(row["both"]) == int(survived) and int(row["tail_match"]) == int(hit[k])
        matched = survived and hit[[k, *tests]].all()
        assert int(row["matched_after_launch"]) == int(matched)
        repeated += int(survived and bool(others))
        corroborated = [i for i in others if hit[i]] if matched else []
        if not survived:
            status = "rejected"
        elif corroborated:
            status = "confirmed"
            first.append(max(k, min(corroborated)) // 8 + 1)
        elif others and kind == "control":
            status = "control_alert"
        elif not matched:
            status = "unassigned"
        else:
            status = "missing_independent_root"
        assert row["status"] == status
        if not survived:
            continue
        for i in others:
            roots = [n[j]["root"] for j in (k, i)]
            idx = [n[j]["proposal"] for j in roots]
            u, v = [pool[j].astype(float) if j >= 0 else a for j in idx]
            center = x[k, -1]
            d, du, dv = rms(u, v), rms(u, center), rms(v, center)
            pairs.append(
                dict(
                    zip(
                        PAIR_COLUMNS,
                        [
                            batch.name,
                            run,
                            kind,
                            k,
                            *tests,
                            i,
                            *roots,
                            *idx,
                            d,
                            du,
                            dv,
                            rms(x[i, -3:], center).max(),
                            int(max(du, dv) <= 0.10),
                            int(d <= 0.10),
                            int(i in corroborated),
                            max(k, i) // 8 + 1,
                        ],
                    )
                )
            )
    alert = int(kind == "control" and bool(repeated))
    assert [int(score[t]) for t in ("nominated", "both_pass", "independent_repeat")] == [
        len(plan),
        both,
        repeated,
    ]
    assert int(score["confirmed"] or 0) == bool(first) and int(score["alert"] or 0) == alert
    assert int(score["first_round"] or 0) == min(first, default=0)
    assert int(score["first_steps"] or 0) == 1280 * min(first, default=0)
    return {
        kind: 1,
        "nominated": len(plan),
        "both": both,
        "repeated": repeated,
        "confirmed": int(bool(first)),
        "alert": alert,
    }


def inspect(batch, controls, pairs):
    panel, method = batch.name.split("-")
    lock, judge = verify(batch, panel, method)
    groups = defaultdict(list)
    for r in read(batch / "rounds.csv"):
        assert (
            r["run"] == f"{r['case']}_{r['seed']}_{r['arm']}"
            and r["path"] == r["run"] + "_" + r["round"] + ".npz"
        )
        assert sha(batch / "predictions" / r["path"]) == r["sha256"]
        groups[r["run"]].append(r)
    expected = {
        f"{Path(k).stem}_{s}_{arm}"
        for k in lock["inputs"]
        for s in range(31901, 31907)
        for arm in ARMS
    }
    assert set(groups) == expected
    costs = read(batch / "costs.csv")
    assert (
        len(costs) == len(expected)
        and {c["run"] for c in costs if int(c["steps"]) == 5120} == expected
    )
    scores = read(batch / "scores/discoveries.csv")
    assert len(scores) == len(expected)
    scores = {r["run"]: r for r in scores}
    assert set(scores) == expected
    records = defaultdict(list)
    for rec in read(batch / "scores/validation.csv"):
        assert rec["run"] in expected
        records[rec["run"]].append(rec)
    segments = defaultdict(list)
    for rec in read(batch / "segments.csv"):
        assert rec["run"] in expected
        segments[rec["run"]].append(rec)
    tally = Counter()
    pools = {}
    geometry = {}
    start = len(pairs)
    for run, rows in groups.items():
        assert [int(r["steps"]) for r in rows] == [1280, 2560, 3840, 5120]
        assert [int(r["round"]) for r in rows] == [1, 2, 3, 4]
        a, x, n, pool, chosen, features = decode(batch, stage.PANELS[panel] / "public", rows)
        assert x.shape == (32, 5, *a.shape) and len(n) == len(segments[run]) == 32
        for node, rec in zip(n, segments[run]):
            assert all(str(val) == rec[key] for key, val in node.items())
        task = rows[0]["case"]
        if task not in geometry:
            geometry[task] = Geometry(a)
        if rows[0]["arm"] in ("direct", "hybrid"):
            assert pool.shape == (64, *a.shape) and len(chosen) == 8 and features.shape == (64, 4)
            assert selected(pool, features) == chosen.tolist(), (
                run,
                chosen,
                selected(pool, features),
            )
            key = (task, rows[0]["seed"])
            sig = hashlib.sha256(pool.tobytes() + chosen.tobytes() + features.tobytes()).digest()
            assert pools.setdefault(key, sig) == sig
            tally["pools"] += 1
            tally["fallback"] += int((chosen < 0).sum())
        else:
            assert not len(pool) and not len(chosen)
            sig = [r["sha256"] for r in rows]
            assert controls.setdefault((panel, run), sig) == sig
        vectors = tail_checks(geometry[task], x, n)
        plan = check_schedule(batch, rows, n, vectors, chosen)
        tally.update(
            review(batch, run, x, n, pool, a, judge, task, plan, scores[run], records[run], pairs)
        )
    out = dict(
        batch=batch.name,
        freeze=sha(batch / "freeze.json"),
        scores=sha(batch / "scores/audit.json"),
        runs=len(groups),
        segments=len(groups) * 32,
        **{
            k: tally[k]
            for k in [
                "positive",
                "control",
                "pools",
                "fallback",
                "nominated",
                "both",
                "repeated",
                "confirmed",
                "alert",
            ]
        },
        pairs=len(pairs) - start,
        close=sum(p["close"] for p in pairs[start:]),
        both_inside=sum(p["both_inside"] for p in pairs[start:]),
    )
    print(out, flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["development", "released"])
    parser.add_argument("tag")
    parser.add_argument("jobs", nargs="*")
    args = parser.parse_args()
    if not __debug__ or not re.fullmatch("r[0-9]+", args.tag):
        raise ValueError("Use assertions and a fresh rNN identifier")
    dest = HERE / "results/2026-12-30" / args.mode / args.tag
    if dest.exists():
        raise FileExistsError(dest)
    pairs = []
    controls = {}
    reports = [inspect(p, controls, pairs) for p in batches(args.mode, args.jobs)]
    dest.mkdir(parents=True)
    for name, rows, fields in [
        ("summary", reports, list(reports[0])),
        ("pairs", pairs, PAIR_COLUMNS),
    ]:
        with (dest / (name + ".csv")).open("x", newline="") as f:
            writer = csv.DictWriter(f, fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
