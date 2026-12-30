"""Select unchanged archive frames under PLAN.md. No search inputs."""

import csv
import hashlib
import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
D1 = FRONT / "d1/v2/transfer"
DATA = D1 / "runs/2026-12-29-D1-E02"
V3 = HERE.parents[1] / "v3/trajectory"
sys.path.append(str(V3))
from select_panel import containing, csv_file, longest, squared, valid  # noqa: E402


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


DOMAINS = sorted(i["domain"] for i in read_csv(DATA / "input/split.csv"))
A1 = json.loads((FRONT / "a1/v1/results/2026-12-29/run-01/public/split.json").read_text())["cases"]


def history():
    for line in (HERE / "preregistered.sha256").read_text().splitlines():
        h, p = line.split("  ")
        assert sha(HERE / p) == h
    assert not set(DOMAINS).intersection(i["domain"] for i in read_csv(V3 / "cases.csv"))
    assert not {i["seq_hash"] for i in read_csv(DATA / "input/split.csv")}.intersection(
        hashlib.sha256(i["sequence"].encode()).hexdigest() for i in A1
    )
    old = [np.array(c[k]) for c in A1 for k in ("a_nm", "b_nm") if k in c]
    for name in ("v1/panel", "v2/heldout", "v3/experimental", "v3/domains", "v3/trajectory"):
        for section in ("public", "sealed"):
            old.extend(np.load(p) for p in sorted((HERE.parents[1] / name / section).glob("*.npy")))
    assert len(old) >= 86
    return old


@lru_cache(None)
def load(domain, t, kind):
    if kind == "positive":
        with np.load(DATA / "long/heldout.npz") as z:
            x = z[f"{domain}_{t}"].astype(float)
            assert x.shape[:2] == (5, 40)
    else:
        files = [DATA / domain / f"{t}_{i}.npz" for i in (1, 2)]
        for p in files:
            assert sha(p) == json.loads(p.with_suffix(".json").read_text())["sha256"]
        x = np.stack([np.load(p)["xyz"] for p in files]).astype(float)
        assert x.shape[:2] == (2, 50)
    return x.reshape(-1, *x.shape[-2:])


def frame_mask(x, old):
    mask = valid(x)
    for y in old:
        if y.shape == x.shape[1:]:
            mask &= squared(x, y).mean(1) > 0.03**2
    return mask


def positives(domain, t, old, counts):
    x = load(domain, t, "positive")
    ok = frame_mask(x, old)
    err = np.array([squared(x, y) for y in x])
    mse = err.mean(axis=2)
    i, j = np.triu_indices(x.shape[1] - 6, 4)
    d = np.linalg.norm(x[:, i + 3] - x[:, j + 3], axis=2)
    idx = np.arange(200)
    rec = dict(
        kind="positive",
        domain=domain,
        K=t,
        frames=len(x),
        valid=int(ok.sum()),
        pairs=0,
        static=0,
        adjacent_or_cross=0,
        passed=0,
    )
    pool = []
    for a in range(200):
        base = d[a]
        native = base <= 0.77
        possible = (idx // 40 != a // 40) & (idx % 40 >= 4)
        rec["pairs"] += int(possible.sum())
        if not (ok[a] and native.any()):
            continue
        keep = ok & ((d[:, native] <= 0.95).mean(axis=1) >= 0.70) & (idx % 40 >= 4)
        changes = ((native & (d >= 0.83)) | ((base >= 0.83) & (d <= 0.77))).sum(axis=1)
        eligible = (
            possible
            & keep
            & (changes >= 3)
            & (mse[a] >= 0.15**2)
            & (mse[a] <= 0.27**2)
            & ((err[:, a] >= 0.15**2).sum(axis=1) >= 4)
        )
        rec["static"] += int(eligible.sum())
        for b in np.flatnonzero(eligible):
            moving = err[b, a] >= 0.15**2
            mask = (mse[b] <= 0.14**2) & (mse[b] < mse[a]) & keep
            near = np.flatnonzero(mask)
            mask[near] = err[b, near][:, moving].mean(1) <= 0.6**2 * err[b, a, moving].mean()
            mask = mask.reshape(5, 40)
            own, _ = containing(mask[b // 40], b % 40)
            if own < 2:
                continue
            rec["adjacent_or_cross"] += 1
            support = [
                longest(m)[0]
                for r, m in enumerate(mask)
                if r not in (a // 40, b // 40) and m.sum() >= 2
            ]
            support.sort(reverse=True)
            if len(support) < 2 or support[0] < 2:
                continue
            pool.append(
                (
                    domain,
                    t,
                    "positive",
                    int(a),
                    int(b),
                    len(support),
                    support[1],
                    support[0],
                    own,
                    0,
                )
            )
    rec["passed"] = len(pool)
    counts.append(rec)
    print(rec, flush=True)
    return sorted(pool, key=lambda p: tuple(-v for v in p[5:9]) + p[3:5])


def controls(domain, t, old, counts):
    x = load(domain, t, "control")
    ok = frame_mask(x, old)
    err = np.array([squared(x, y) for y in x])
    mse = err.mean(2)
    rec = dict(
        kind="control",
        domain=domain,
        K=t,
        frames=len(x),
        valid=int(ok.sum()),
        pairs=0,
        static=0,
        adjacent_or_cross=0,
        passed=0,
    )
    pool = []
    pairs = [(a, b) for a in range(50) for b in range(50, 100)] + [
        (a, a + 1) for a in range(100) if a % 50 != 49
    ]
    rec["pairs"] = len(pairs)
    for a, b in pairs:
        if not (ok[a] and ok[b] and mse[b, a] <= 0.03**2 and err[b, a].max() < 0.1**2):
            continue
        rec["static"] += 1
        level = 0 if a % 50 == b % 50 else (1 if b // 50 != a // 50 else 2)
        other = 1 - a // 50
        m = ((mse[a] <= 0.1**2) & (mse[b] <= 0.1**2) & ok).reshape(2, 50)
        n = longest(m[other])[0]
        if level == 2 and n < 3:
            continue
        rec["adjacent_or_cross"] += 1
        pool.append((domain, t, "control", a, b, 1, 0, n, 0, level))
    rec["passed"] = len(pool)
    counts.append(rec)
    print(rec, flush=True)
    return pool


def coords(p):
    x = load(*p[:3])
    return x[p[3]], x[p[4]]


def matches(p, y):
    a, b = coords(p)
    delta = squared(a[None], b)[0]
    moved = delta >= 0.15**2
    q = squared(y[None], b)[0]
    return (
        q.mean() <= 0.14**2
        and q.mean() < squared(y[None], a).mean()
        and q[moved].mean() <= 0.6**2 * delta[moved].mean()
    )


def choose(pool, neg):
    def compatible(q, chosen):
        return all(
            not matches(p, coords(q)[0]) for p in chosen if p[0] == q[0] and p[2] == "positive"
        )

    def allowed(chosen):
        return len({q[0] for q in neg if compatible(q, chosen)}) >= 2

    selected = []
    used = set()
    for p in pool:
        if p[0] not in used and allowed(selected + [p]):
            selected.append(p)
            used.add(p[0])
    if len(selected) < 3:
        for p in pool:
            if p[0] not in used:
                continue
            q = next(q for q in selected if q[0] == p[0])
            a, b = coords(p)
            c, d = coords(q)
            if (
                min(squared(a[None], c).mean(), squared(b[None], d).mean()) >= 0.15**2
                and not any((matches(p, c), matches(q, a), matches(p, d), matches(q, b)))
                and allowed(selected + [p])
            ):
                selected.append(p)
                break
    controls_used = set()
    for p in sorted(neg, key=lambda p: (p[0] in used, p[-1], p[1], p[0], p[3], p[4])):
        if p[0] in controls_used:
            continue
        if not compatible(p, selected):
            continue
        selected.append(p)
        controls_used.add(p[0])
        if len(controls_used) == 2:
            break
    np.random.default_rng(864129).shuffle(selected)
    return selected


def build():
    counts = []
    old = history()
    pool = [p for t in (320, 348, 379) for d in DOMAINS for p in positives(d, t, old, counts)]
    neg = [p for t in (320, 348) for d in DOMAINS for p in controls(d, t, old, counts)]
    selected = choose(pool, neg)
    print(selected)
    return counts, pool + neg, selected


def judge_source(ids):
    old = (V3 / "judge.py").read_text()
    src = '("d01", "d02", "d03", "d04", "d05", "d06")'
    assert old.count(src) == 1
    return old.replace(src, "(" + ", ".join(f'"{i}"' for i in ids) + ")")


def write_panel():
    import gzip
    import io

    counts, pool, selected = build()
    ids = [f"r{i + 1:02d}" for i in range(len(selected))]
    assert len(ids) == 5
    case_rows = []
    for name in ("public", "sealed"):
        (HERE / name).mkdir()
    with (HERE / "judge.py").open("x") as f:
        f.write(judge_source(ids))
    for name, p in zip(ids, selected, strict=True):
        domain, t, kind, a, b, *_ = p
        x, y = coords(p)
        n = 40 if kind == "positive" else 50
        rank = 1 + sum(q[0] == domain and q[2] == kind for q in pool[: pool.index(p)])
        case_rows.append(
            dict(
                case=name,
                kind=kind,
                domain=domain,
                n_ca=len(x),
                K=t,
                a_rep=a // n,
                a_frame=a % n,
                b_rep=b // n,
                b_frame=b % n,
                ab_nm=round(np.sqrt(squared(x[None], y).mean()), 8),
                rank_domain=rank,
            )
        )
        np.save(HERE / f"public/{name}.npy", x)
        np.save(HERE / f"sealed/{name}.npy", y)
    csv_file(HERE / "cases.csv", case_rows)
    csv_file(HERE / "screen.csv", counts)
    f = io.StringIO()
    w = csv.writer(f, lineterminator="\n")
    cols = "domain K kind a_index b_index supporters second_run longest_run own_run control_tier"
    w.writerow(cols.split())
    w.writerows(pool)
    with (HERE / "sealed/passed.csv.gz").open("xb") as out:
        out.write(gzip.compress(f.getvalue().encode(), mtime=0))


if __name__ == "__main__":
    write_panel()
