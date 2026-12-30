"""Pure NumPy replay on the archived, unsealed V7 observables."""

import csv
import sys

import common as c
import numpy as np

sys.path.insert(0, str(c.B))
import modes  # noqa: E402
import visits  # noqa: E402

SCALE = np.repeat([1000, 10000, 1000], [28, 60, 8])


def projection():
    g = np.load(c.INPUT)["geometry"][0] / SCALE
    model = modes.fit(g[:2], "tica", 4, 12, 0.001)
    q = modes.project(g, model)
    np.testing.assert_allclose(q, modes.project(g, c.model()), rtol=1.0e-8, atol=1.0e-8)
    return q


def table(path, rows):
    with path.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def verify_md(out):
    wall = c.read(out / "wall.json")
    assert c.digest(out / "md.json") == wall["md_hash"]
    for path, sha in wall["sources"].items():
        assert c.digest(c.HERE / path) == sha
    meta = c.read(out / "proposal.json")
    assert meta["source"] == c.SHA and meta["model"] == c.digest(c.STATES)
    assert meta["geometry"] == c.digest(c.INPUT) and meta["archive"] == c.digest(
        out / "bridges.npz"
    )
    paths = []
    energies = []
    logs = []
    for i, part in enumerate(c.read(out / "md.json")["ledger"]):
        file = out / f"path{i}.npz"
        assert part["path"] == i and part["sha"] == c.digest(file)
        with np.load(file) as data:
            paths.append(data["xyz"])
            energies.append(data["energy"])
        for row in part["rows"]:
            j, k = row["node"], row["repeat"]
            assert i == row["path"]
            seed = c.SEED + 1000 * i + 100 * j + 2 * k
            assert row["thermostat_seed"] == seed and row["velocity_seed"] == seed + 1
            assert row["weight"] == 1 / 16
            if row["error"]:
                raise RuntimeError("MD failure retained in md.json: " + row["error"])
            logs.append(row)
    assert sorted((r["path"], r["node"], r["repeat"]) for r in logs) == list(np.ndindex(8, 5, 2))
    xyz = np.array(paths)
    assert (
        xyz.shape == (8, 5, 2, 6, 799, 3) and np.isfinite(xyz).all() and np.isfinite(energies).all()
    )
    return xyz, np.array(energies), logs


def distances(x, ref):
    """RMSD of each C-alpha test frame after independent proper rigid superposition."""
    a = x - x.mean(-2, keepdims=True)
    b = ref - ref.mean(-2, keepdims=True)
    u, _, v = np.linalg.svd(a.swapaxes(-1, -2) @ b)
    u[..., :, -1] *= np.linalg.det(u @ v)[..., None]
    return np.sqrt(np.mean(np.sum((a @ (u @ v) - b) ** 2, axis=-1), axis=-1))


def heldout(q):
    spans = []
    events = []
    directions = []
    for n in (1, 3):
        lab, rows = zip(*(visits.label(x, 0.6, 0.1, n, 1.0) for x in q), strict=True)
        for info in visits.summarize(q, lab, rows, 1.0):
            spans.append(dict(frames=n, **info))
        for r, trace in enumerate(rows, 2):
            for v in trace:
                events.append(dict(frames=n, replica=r, **v))
            s = np.array([v["state"] for v in trace], int)
            directions.append(
                dict(
                    frames=n,
                    replica=r,
                    negative_to_positive=int(sum(np.diff(s) > 0)),
                    positive_to_negative=int(sum(np.diff(s) < 0)),
                )
            )
    return spans, events, directions


def chirality(x):
    """Compare C-alpha tetrahedral signs to a reference in the public topology."""
    ref = np.array([[float(row[j : j + 8]) for j in (30, 38, 46)] for row in c.lines])
    groups = {}
    for k, row in enumerate(c.lines):
        groups.setdefault(row[22:26], {})[row[12:16].strip()] = k
    keys = ("N", "CA", "C", "CB")
    n, a, b, g = np.array(
        [[r[key] for key in keys] for r in groups.values() if set(keys) <= r.keys()]
    ).T

    def volume(z):
        z = z.astype(float)
        return np.sum(
            np.cross(z[..., n, :] - z[..., a, :], z[..., b, :] - z[..., a, :])
            * (z[..., g, :] - z[..., a, :]),
            axis=-1,
        )

    return np.sum(volume(x) * volume(ref) <= 0, axis=-1)


def classify(q, d):
    """Five observation times. The pre-settling minimized snapshot is not an observation."""
    q = q[..., 1:] * d
    ok = (q.min(-1) > 0.10) & (q[..., -1] >= 0.6)
    opposite = np.any(
        np.lib.stride_tricks.sliding_window_view(q, 3, axis=-1).max(-1) <= -0.6, axis=-1
    )
    return ok, opposite


def analyze(out, refpath, dest):
    xyz, energy, logs = verify_md(out)
    qa = projection()
    with np.load(refpath) as data:
        q = data["geometry"] / SCALE @ c.model()["weight"] + c.model()["offset"]
        ref = data["ca_nm"].astype(float)
        ids = data["ids"]
        selected = data["selected_nm"]
    with np.load(out / "bridges.npz") as x:
        raw = x["raw"]
        dirs = x["direction"]
        pairs = x["pairs"]
        costs = x["costs"]
        np.testing.assert_allclose(x["q"], qa[:2].ravel(), atol=1e-8)
    reconstruct(ids, selected, pairs, costs, raw, dirs, qa)
    assert np.isfinite(q).all() and len(q) == 520 and ref.shape == (5, 400, 50, 3)
    raw_q = q[:40].reshape(8, 5)
    md_q = q[40:].reshape(8, 5, 2, 6)
    qhold = qa[2:]
    spans, events, switches = heldout(qhold)
    for key, rows in [("dwell", spans), ("visits", events), ("switches", switches)]:
        table(dest / f"{key}.csv", rows)
    summaries, nearest, obs, proposals = [], [], [], []
    rflip, mflip = chirality(raw), chirality(xyz)
    for i, d in enumerate(dirs):
        source, target = -d, d
        start, direct = classify(md_q[i, 0], source)
        end, back = classify(md_q[i, 4], target)
        mono = (np.diff(md_q[i, :, :, -1], axis=0) * d >= 0).all(0)
        accepted = bool(start.all() and end.all())
        summaries.append(
            dict(
                path=i,
                direction=d,
                raw_start=raw_q[i, 0],
                raw_end=raw_q[i, 4],
                raw_goal=bool(raw_q[i, 4] * d >= 0.6),
                source_ok=bool(start.all()),
                target_ok=bool(end.all()),
                pair_ok=accepted,
                direct_hits=int(direct.sum()),
                reverse_hits=int(back.sum()),
                monotone=bool(mono.all()),
                accepted_monotone=bool(accepted and mono.all()),
                flips_raw_nodes=int(sum(rflip[i] > 0)),
                flips_final_nodes=int(sum((mflip[i, :, :, -1] > 0).any(1))),
            )
        )
        for a, (s, t, u) in enumerate(pairs[i]):
            proposals.append(
                dict(
                    path=i,
                    direction=d,
                    candidate=a,
                    source=s,
                    anchor=t,
                    donor=u,
                    cost_nm2=costs[i, a],
                    selected=bool(a == costs[i].argmin()),
                )
            )
        for j in range(5):
            for k in range(2):
                obs.append(
                    dict(
                        path=i,
                        node=j,
                        repeat=k,
                        direction=d,
                        weight=1 / 16,
                        raw_q=raw_q[i, j],
                        raw_inversions=rflip[i, j],
                        min_q=md_q[i, j, k, 0],
                        **{f"q_{a*250}fs": v for a, v in enumerate(md_q[i, j, k, 1:])},
                        final_inversions=mflip[i, j, k, -1],
                        U_min_kJ_mol=energy[i, j, k, 0],
                        U_end_kJ_mol=energy[i, j, k, -1],
                    )
                )
            if j in (0, 4):
                expected = source if j == 0 else target
                for b, z in enumerate([raw[i, j], *xyz[i, j, :, -1]]):
                    dist = distances(z[c.ca].astype(float), ref)
                    train = dist[:2].min()
                    for r in range(2, 5):
                        same = qa[r] * expected >= 0.6
                        other = qa[r] * expected <= -0.6
                        a = float(dist[r, same].min())
                        t = float(dist[r, other].min())
                        nearest.append(
                            dict(
                                path=i,
                                node=j,
                                repeat=b - 1,
                                direction=d,
                                replica=r,
                                side=expected,
                                same_nm=a,
                                opposite_nm=t,
                                closer=int(a < t),
                                train_nm=train,
                            )
                        )
    for name, rows in [
        ("summary", summaries),
        ("nearest", nearest),
        ("nodes", obs),
        ("candidates", proposals),
    ]:
        table(dest / f"{name}.csv", rows)
    return summaries


def reconstruct(ids, selected, pairs, costs, raw, dirs, qa):
    train = np.full((800, 799, 3), np.nan)
    train[ids] = selected
    np.testing.assert_array_equal(ids, np.unique(pairs))
    rng = np.random.default_rng(c.SEED)
    q = qa[:2].ravel()
    for offset, d in enumerate((1, -1)):
        src = np.where(q * d <= -0.8)[0]
        dst = np.where(q * d >= 0.8)[0]
        for k, i in enumerate(rng.choice(src, 4, replace=False)):
            ix = offset * 4 + k
            assert d == dirs[ix]
            a = rng.choice(dst, 8, replace=False)
            b = np.array([rng.choice(dst[dst != j]) for j in a])
            np.testing.assert_array_equal(pairs[ix], np.column_stack((np.full(8, i), a, b)))
            u = c.orient(train[a], train[i])
            v = c.orient(train[b], u)
            cost = np.mean(np.sum((u[:, c.ca] - train[i, c.ca]) ** 2, axis=-1), axis=1) + np.mean(
                np.sum((u[:, c.heavy] - v[:, c.heavy]) ** 2, axis=-1), axis=1
            )
            np.testing.assert_allclose(costs[ix], cost, atol=1e-9)
            win = np.argmin(cost)
            bridge = np.linspace(train[i], u[win] * 0.85 + v[win] * 0.15, 5)
            np.testing.assert_allclose(bridge, raw[ix], rtol=1e-6, atol=1e-6)
