"""Inspect the first corroborating pair per successful run plus near-miss pairs."""

import csv
import re
import sys
from collections import defaultdict

import audit as au
import numpy as np

D = au.HERE / "results/2026-12-30"


def square(x, reference):
    r = au.align(x, reference) - reference
    return (r[:, 3:-3] ** 2).sum(axis=2)


def metrics(x, a, b, moving, scale):
    ra = np.sqrt(square(x, a).mean(axis=1))
    err = square(x, b)
    rb = np.sqrt(err.mean(axis=1))
    ratio = np.sqrt(err[:, moving].mean(axis=1) / scale)
    return ra, rb, ratio, (rb <= 0.14) & (rb < ra) & (ratio <= 0.60)


def changes(x, i, j, d0):
    d = au.norm(x[:, i] - x[:, j])
    return ((d0 <= 0.77) & (d >= 0.83)) | ((d0 >= 0.83) & (d <= 0.77))


def detail(batch, run, record, judge):
    panel = au.stage.PANELS[batch.name.split("-")[0]]
    task = run.split("_")[0]
    b = np.load(panel / "sealed" / (task + ".npy"))
    raw = [r for r in au.read(batch / "rounds.csv") if r["run"] == run]
    assert all(au.sha(batch / "predictions" / r["path"]) == r["sha256"] for r in raw)
    a, x, n, pool, chosen, _ = au.decode(batch, panel / "public", raw)
    delta = square(a[None], b)[0]
    moving = delta >= 0.15**2
    scale = delta[moving].mean()
    i, j = np.array(np.triu_indices(len(a) - 6, k=4)) + 3
    d0 = au.norm(a[i] - a[j])
    ref = changes(b[None], i, j, d0)[0]
    nodes = [int(record[k]) for k in ("node", "launch1", "launch2", "other")]
    center = x[nodes[0], -1]
    assert au.witness(nodes[0], nodes[3], n, x)
    pid = [int(record[k]) for k in ("index1", "index2")]
    assert all(q in chosen and q >= 0 for q in pid)
    xp = pool.astype(float)
    _, _, _, matched = metrics(xp, a, b, moving, scale)
    assert np.array_equal(matched, judge(task, xp)[1])
    summary = dict(
        batch=batch.name,
        run=run,
        round=record["round"],
        node=nodes[0],
        test1=nodes[1],
        test2=nodes[2],
        other=nodes[3],
        p1=pid[0],
        p2=pid[1],
        raw_match=matched.sum(),
        selected_match=matched[chosen].sum(),
        start1_match=int(matched[pid[0]]),
        start2_match=int(matched[pid[1]]),
        starts_nm=record["start_rms_nm"],
        start1_center_nm=record["start1_center_nm"],
        start2_center_nm=record["start2_center_nm"],
        all_match=int(record["all_match"]),
    )
    rows = []
    for role, o in zip(("nominee", "check1", "check2", "other"), nodes):
        tail = x[o, -3:]
        ra, rb, ratio, hit = metrics(tail, a, b, moving, scale)
        assert np.array_equal(hit, judge(task, tail)[1]) and n[o]["gate"] == "pass"
        shifted = changes(tail, i, j, d0)
        shared = (shifted & ref).sum(1)
        stable = shifted.all(axis=0)
        for t in range(3):
            rows.append(
                dict(
                    batch=batch.name,
                    run=run,
                    role=role,
                    node=o,
                    root=n[o]["root"],
                    step=96 + 32 * t,
                    rms_A_nm=ra[t],
                    rms_B_nm=rb[t],
                    moving_ratio=ratio[t],
                    center_nm=au.rms(tail[t], center),
                    match_B=int(hit[t]),
                    changed=shifted[t].sum(),
                    shared_B=shared[t],
                    stable=stable.sum(),
                    stable_shared_B=(stable & ref).sum(),
                    B_change=ref.sum(),
                )
            )
    assert int(all(r["match_B"] for r in rows)) == summary["all_match"]
    assert all(r["match_B"] for r in rows[:9])
    return summary, rows


def collect(mode, tag):
    folder = D / mode / tag
    root = au.RUNS / ("blind" if mode == "released" else "development")
    jobs = defaultdict(list)
    for r in au.read(folder / "pairs.csv"):
        if r["kind"] == "positive":
            jobs[r["batch"], r["run"]].append(r)
    summaries, frames = [], []
    checks = {}
    for (name, run), group in sorted(jobs.items()):
        batch = root / name
        if name not in checks:
            panel, method = name.split("-")
            _, judge = au.verify(batch, panel, method)
            verdict = {
                (r["run"], r["node"]): r["status"] for r in au.read(batch / "scores/validation.csv")
            }
            scores = {r["run"]: r for r in au.read(batch / "scores/discoveries.csv")}
            checks[name] = (judge, verdict, scores)
        judge, verdict, scores = checks[name]
        confirmed = [r for r in group if r["all_match"] == "1"]
        assert bool(confirmed) == bool(int(scores[run]["confirmed"]))
        near = [r for r in group if verdict[run, r["node"]] == "missing_independent_root"]
        if not confirmed and not near:
            continue
        winner = min(
            confirmed or near, key=lambda r: tuple(int(r[k]) for k in ("round", "node", "other"))
        )
        if confirmed:
            assert scores[run]["first_round"] == winner["round"]
        s, rows = detail(batch, run, winner, judge)
        summaries.append(s)
        frames.extend(rows)
    return summaries, frames


if __name__ == "__main__":
    tag = sys.argv[1]
    assert re.fullmatch("r[0-9]+", tag) and __debug__
    au.batches("released", [])
    a, b = collect("development", "r02")
    c, d = collect("released", "r01")
    target = D / "details" / tag
    target.mkdir(parents=True, exist_ok=False)
    for name, rows in [("examples", a + c), ("tails", b + d)]:
        with (target / (name + ".csv")).open("x", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
