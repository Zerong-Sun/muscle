"""Reconstruct evidence from frozen coordinates independently of the primary scorer."""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from search_atomic import Model  # noqa: E402

D = ROOT / "results/2026-12-29"
PROD = D / "production"
SCORES = D / "scores"
REF = ROOT / "reference"
CENTERS = np.array([-60, 60, 180])
A = REF / "public/start.pdb"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def decode(s):
    return {tuple(map(int, k.split("/"))) for k in s.split("|") if k}


def key(r):
    return int(r["site"]), int(r["state"])


def dist(x, y):
    return abs((x - y + 180.0) % 360.0 - 180.0)


def chi(xyz):
    # Different formula from search_atomic. Use oriented plane normals.
    u, v, w = np.moveaxis(np.diff(xyz, axis=-2), -2, 0)
    p = np.cross(u, v)
    q = np.cross(v, w)
    a = (p * q).sum(-1)
    b = (np.cross(p, q) * v).sum(-1) / np.linalg.norm(v, axis=-1)
    return np.degrees(np.arctan2(b, a))


def consecutive(mask, n):
    run = 0
    for i, x in enumerate(mask):
        run = (run + 1) if x else 0
        if run >= n:
            yield i


def geometry(x, ca, base):
    y = x[:, ca]
    bond = np.linalg.norm(np.diff(y, axis=1), axis=-1)
    i, j = np.triu_indices(35, k=2)
    gaps = np.linalg.norm(y[:, i] - y[:, j], axis=-1)
    pair = np.array(np.triu_indices(29, 4)) + 3
    a, b = pair[:, np.linalg.norm(base[ca[pair[0]]] - base[ca[pair[1]]], axis=-1) <= 0.77]
    contacts = (np.linalg.norm(y[:, a] - y[:, b], axis=-1) <= 0.95).mean(axis=1)
    adj = np.linalg.norm(np.diff(y[:, 3:-3], axis=0), axis=-1).max(axis=1)
    valid = (bond.min(1) >= 0.27) & (bond.max(1) <= 0.46) & (gaps.min(1) > 0.25) & (contacts >= 0.7)
    return valid, adj


def observations(x, context):
    ca, base, sites, idx, theta0, home = context
    valid, adj = geometry(x, ca, base)
    theta = chi(x[:, idx])
    labels = {}
    for i, site in enumerate(sites):
        for t in CENTERS:
            if home[i] == t:
                continue
            labels[int(site), int(t)] = (dist(theta[:, i], t) <= 40.0) & (
                dist(theta[:, i], theta0[i]) >= 60.0
            )
    return theta, labels, valid, adj


def labels4(x, context):
    _, labels, valid, adj = observations(x[-4:], context)
    ok = valid.all() and adj.min() > 1e-6
    return bool(ok), {k for k, h in labels.items() if ok and h.all()}


def first_times(x, context):
    theta, labels, valid, adj = observations(x, context)
    own = {}
    for k, h in labels.items():
        j = context[2].index(k[0])
        home = dist(theta[:, j], context[-1][j]) <= 40.0
        t = -1
        times = []
        for region in [h, home, h]:
            t = next(
                (
                    i
                    for i in consecutive(valid & region, 10)
                    if i - 9 > t and adj[i - 9 : i].min() > 1e-6
                ),
                len(x),
            )
            times.append(str((t + 1) / 10) if t < len(x) else "")
        own[k] = times
    return own


def read_context():
    atoms = [line for line in A.read_text().splitlines() if line.startswith("ATOM")]
    ca = [i for i, r in enumerate(atoms) if r[12:16].strip() == "CA"]
    rows = read(REF / "sealed/sites.csv")
    idx = np.array([list(map(int, r["indices_zero_based"].split())) for r in rows])
    sites = [int(r["site"]) for r in rows]
    home = np.array([int(r["a_state"]) for r in rows])
    with np.load(PROD / "restart_6731/trace.npz") as f:
        base = f["initial"][0]
    theta0 = chi(base[idx])
    assert np.array_equal(home, CENTERS[dist(theta0[:, None], CENTERS).argmin(1)])
    return np.array(ca), base, sites, idx, theta0, home


def trial(rec, context, gold):
    label = rec["trial"]
    d = PROD / label
    with np.load(d / "trace.npz") as z:
        f = z["frames"].astype(float)
        initial = z["initial"]
        assert all(np.isfinite(z[k]).all() for k in z)
    seg = read(d / "segments.csv")
    attempt = read(d / "challenges.csv")
    cost = read(d / "rounds.csv")
    assert len(cost) == len(attempt) == 3 and len(seg) == len(f) == 18
    roots = []
    labels = []
    candidates = []
    seed = int(rec["seed"])
    for i, row in enumerate(seg):
        parent = int(row["parent"])
        if parent < 0:
            root = i
            if not row["injected"]:
                assert np.array_equal(initial[i], context[1])
        else:
            assert parent < i and parent % 6 < 4
            root = roots[parent]
            assert np.array_equal(initial[i].astype("f4"), f[parent, -1])
        roots.append(root)
        assert root == int(row["root"])
        velocity = seed * 100 + i if i % 6 >= 4 or parent < 0 else 0
        assert velocity == int(row["velocity_seed"])
        valid, y = labels4(f[i], context)
        assert y == decode(row["tail"]) and valid == bool(int(row["valid"]))
        labels.append(y)
        if i % 6 < 4:
            candidates.append(i)
    records = []
    submitted = {}
    for j, row in enumerate(attempt):
        center = int(row["center"])
        v1, v2 = j * 6 + 4, j * 6 + 5
        assert all(int(seg[i]["parent"]) == center for i in (v1, v2))
        if center < 0:
            assert not row["nomination"] and not row["both"]
            continue
        assert center // 6 == j and center in candidates
        assert decode(row["nomination"]) == labels[center]
        both = labels[center] & labels[v1] & labels[v2]
        assert both == decode(row["both"])
        for k in sorted(both):
            witnesses = [i for i in candidates if k in labels[i] and roots[i] != roots[center]]
            if not witnesses:
                continue
            # Round-end costs. Cross-check by chronological prefixes, including the two probes.
            end = next(r for r in (6, 12, 18) if v2 < r and any(i < r for i in witnesses))
            secondary = witnesses[0]
            primary_root = roots[center]
            secondary_root = roots[secondary]
            records.append(
                dict(
                    trial=label,
                    site=k[0],
                    state=k[1],
                    target=int(k in gold),
                    center=center,
                    center_root=primary_root,
                    other_segment=secondary,
                    other_root=secondary_root,
                    center_injected=seg[primary_root]["injected"],
                    other_injected=seg[secondary_root]["injected"],
                    center_set_this_angle=int(k in decode(seg[primary_root]["injected"])),
                    other_set_this_angle=int(k in decode(seg[secondary_root]["injected"])),
                    earliest_steps=end * 500,
                )
            )
            submitted[k] = min(end * 500, submitted.get(k, 9001))
    assert set(submitted) == decode(rec["submitted"])
    hits = set(submitted) & gold
    assert hits == decode(rec["matched"]) and set(submitted) - gold == decode(rec["unknown"])
    expected = min((submitted[k] for k in hits), default=None)
    assert str(expected or "") == rec["first_steps"]
    assert int(rec["censored"]) == int(not hits)
    if expected:
        first = cost[expected // 3000 - 1]
        assert (first["cpu_s"], first["wall_s"]) == (rec["first_cpu_s"], rec["first_wall_s"])
    for r in read(SCORES / "targets.csv"):
        if r["trial"] == label:
            step = submitted.get(key(r))
            assert str(step or "") == r["first_steps"] and int(r["censored"]) == (step is None)
            if step:
                c = cost[step // 3000 - 1]
                assert (c["cpu_s"], c["wall_s"]) == (r["first_cpu_s"], r["first_wall_s"])
    return records


def controls():
    m = Model(A, 408181)
    with np.load(PROD / "direct_6734/trace.npz") as z:
        f = z["frames"][6].astype(float)
    tests = {"original": f.copy(), "repeat": np.repeat(f[:1], 10, axis=0)}
    tests["tiny_jitter"] = tests["repeat"].copy()
    tests["tiny_jitter"][:, m.ca[10], 0] += 2e-6 * np.arange(10)
    tests["overlap_ca"] = f.copy()
    tests["overlap_ca"][:, m.ca[0]] = f[:, m.ca[3]]
    tests["overlap_side"] = f.copy()
    tests["overlap_side"][:, m.idx[6, 3]] = f[:, m.idx[7, 3]]
    tests["distort_end"] = f.copy()
    tests["distort_end"][:, m.ca[0], 0] += 1
    tests["end_only"] = np.repeat(m.x[None], 10, axis=0)
    tests["end_only"][:, m.ca[0], 0] += 0.001 * np.arange(10)
    tests["shuffle"] = f[[8, 2, 0, 3, 6, 7, 9, 1, 5, 4]]
    out = []
    for label, x in tests.items():
        ok, y, _, _ = m.describe(x)
        out.append(
            dict(control=label, passed=int(ok), labels=" ".join(f"{s}/{t}" for s, t in sorted(y)))
        )
    return out


def main(out):
    context = read_context()
    gold = {key(r) for r in read(REF / "sealed/targets.csv")}
    records = []
    rows = read(SCORES / "discoveries.csv")
    for r in rows:
        records.extend(trial(r, context, gold))
    n = 0
    visits = read(SCORES / "visits.csv")
    for r in read(D / "returns/costs.csv"):
        with np.load(D / "returns" / r["filename"]) as z:
            expected = first_times(z["frames"].astype(float), context)
        for row in visits:
            if row["replica"] == r["replica"]:
                assert expected[key(row)] == [
                    row[k] for k in ("arrival_ps", "home_ps", "rearrival_ps")
                ]
                n += 1
    assert n == len(visits) == 288
    for r in read(D / "extended/costs.csv"):
        with np.load(D / "extended" / r["filename"]) as z:
            x = z["frames"].astype(float)
            with np.load(PROD / r["trial"] / "trace.npz") as parent:
                assert np.array_equal(z["initial"], parent["frames"][int(r["center"]), -1])
        valid, y = labels4(x, context)
        assert valid == bool(int(r["valid"])) and (key(r) in y) == bool(int(r["tail4"]))
        j = context[2].index(key(r)[0])
        angle = chi(x[:, context[3][j]])
        assert bool(int(r["all_well"])) == (dist(angle, key(r)[1]) <= 60.0).all()
        assert bool(int(r["all_core"])) == (dist(angle, key(r)[1]) <= 40.0).all()
    write(out / "roots.csv", records)
    write(out / "controls.csv", controls())
    print(len(rows), "trials", len(records), "confirmed", len(gold), "targets", n, "visits")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
