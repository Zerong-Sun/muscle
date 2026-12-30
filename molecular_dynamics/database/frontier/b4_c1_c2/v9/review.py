"""Matched replay across V7 and V9 bridges. Only projection rebuilding requires MDTraj."""

import argparse
import csv
import sys
from pathlib import Path
from time import perf_counter

START = perf_counter()
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v7"))
import evaluate as e  # noqa: E402
import local_frames as lf  # noqa: E402
import numpy as np  # noqa: E402
import stress  # noqa: E402

c = lf.c
OLD = lf.OUT7


def load(out):
    wall = c.read(out / "wall.json")
    for key, sha in wall["sources"].items():
        assert c.digest(lf.HERE / key) == sha
    assert wall["md_hash"] == c.digest(out / "md.json")
    proposal = c.read(out / "proposal.json")
    assert c.digest(out / "bridges.npz") == proposal["archive"]
    assert c.digest(out / "original/bridges.npz") == proposal["old_sha"]
    with np.load(out / "bridges.npz") as z:
        raw = z["raw"]
        dirs = z["direction"]
    with np.load(OLD / "bridges.npz") as z:
        previous = z["raw"]
        np.testing.assert_array_equal(dirs, z["direction"])
        np.testing.assert_array_equal(raw[:, [0, 4]], previous[:, [0, 4]])
        np.testing.assert_allclose(lf.fit(previous), raw, atol=2e-6, rtol=1e-6)
    arrays, rows = [], []
    for i, part in enumerate(c.read(out / "md.json")["ledger"]):
        file = out / f"path{i}.npz"
        assert part["path"] == i and c.digest(file) == part["sha"]
        with np.load(file) as z:
            assert np.isfinite(z["energy"]).all()
            arrays.append(z["xyz"])
        for row in part["rows"]:
            j, k = row["node"], row["repeat"]
            assert i == row["path"] and not row["error"] and row["weight"] == 1 / 16
            assert row["thermostat_seed"] == lf.SEED9 + 1000 * i + 100 * j + 2 * k
            assert row["velocity_seed"] == 1 + row["thermostat_seed"]
            rows.append(row)
    assert sorted((r["path"], r["node"], r["repeat"]) for r in rows) == list(np.ndindex(8, 5, 2))
    xyz = np.array(arrays)
    assert xyz.shape == (8, 5, 2, 6, 799, 3) and np.isfinite(xyz).all()
    return previous, raw, dirs, xyz, rows


def project(out, dest):
    import mdtraj as md

    sys.path.insert(0, str(lf.V7))
    from score import features

    rot = stress.BASE / "rotation/frozen.json"
    assert c.digest(rot) == rot.with_suffix(".sha256").read_text().split()[0]
    axes = np.array([r["matrix"] for r in c.read(rot)["rotations"]])
    top = md.Topology()
    chain = top.add_chain()
    i = -1
    for name, j, label, s in c.read(stress.BASE / "inputs/starts.json")["atoms"]:
        if i != j:
            residue = top.add_residue(label, chain)
            i = j
        top.add_atom(name, md.element.get_by_symbol(s), residue)
    _, raw, _, xyz, _ = load(out)
    x = np.concatenate([raw.reshape(-1, 799, 3), xyz.reshape(-1, 799, 3)])
    all_g = features(x * 10, top)
    ends = xyz[:, [0, 4], :, 1:].reshape(-1, 799, 3).astype(float)
    center = ends.mean(1, keepdims=True)
    rotated = np.array(
        [features(((ends - center) @ r + center).astype("f4") * 10, top) for r in axes]
    )
    np.savez_compressed(dest / "features.npz", main=all_g, rotated=rotated)
    return md.__version__


def lengths(x):
    bonds = np.loadtxt(c.DATA / (c.CODE + ".bonds"), dtype=int)
    i, j = bonds[np.isin(bonds, c.heavy).all(axis=1)].T
    lens = np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)
    return np.stack([lens.min(-1), lens.max(-1)], axis=-1)


def check(out, archive, dest):
    prev, raw, dirs, xyz, logs = load(out)
    ref = c.model()
    with np.load(archive / "features.npz") as g:
        q = g["main"] / e.SCALE @ ref["weight"] + ref["offset"]
        rot = g["rotated"] / e.SCALE @ ref["weight"] + ref["offset"]
    assert np.isfinite(q).all() and np.isfinite(rot).all()
    raw_q = q[:40].reshape(8, 5)
    md_q = q[40:].reshape(8, 5, 2, 6)
    with np.load(OLD / "analysis/reference.npz") as data:
        reference = data["ca_nm"][2:].astype(float)
    qtest = e.projection()[2:]
    _, _, _ = e.heldout(qtest)
    with (OLD / "analysis/summary.csv").open() as f:
        old = list(csv.DictReader(f))
    old_xyz, _, _ = e.verify_md(OLD)
    flips = stress.flips(xyz.astype(float))
    if flips:
        e.table(dest / "flips.csv", flips)
    inversion = e.chirality(xyz)
    old_inversion = e.chirality(old_xyz)
    assert inversion.sum() == len(flips)
    nodes, paths, nearest, orientation = [], [], [], []
    bounds = lengths(raw)
    old_bounds = lengths(prev)
    for i, d in enumerate(dirs):
        source, hits = e.classify(md_q[i, 0], -d)
        target, _ = e.classify(md_q[i, 4], d)
        ends = bool(source.all() and target.all())
        monotone = bool((np.diff(md_q[i, :, :, -1], axis=0) * d >= 0).all())
        clean = not (inversion[i].any() or e.chirality(raw[i]).any())
        paths.append(
            dict(
                path=i,
                direction=d,
                old_endpoints=old[i]["pair_ok"],
                new_endpoints=ends,
                old_monotone=old[i]["monotone"],
                new_monotone=monotone,
                old_chirality=not old_inversion[i].any(),
                new_chirality=clean,
                accepted=bool(ends and monotone and clean),
                direct_hits=int(hits.sum()),
            )
        )
        for j in range(5):
            for k in range(2):
                nodes.append(
                    dict(
                        path=i,
                        node=j,
                        repeat=k,
                        weight=1 / 16,
                        raw_q=raw_q[i, j],
                        min_q=md_q[i, j, k, 0],
                        **{f"q_{n*250}fs": v for n, v in enumerate(md_q[i, j, k, 1:])},
                        old_shortest_nm=old_bounds[i, j, 0],
                        old_longest_nm=old_bounds[i, j, 1],
                        shortest_nm=bounds[i, j, 0],
                        longest_nm=bounds[i, j, 1],
                        old_min_flip=old_inversion[i, j, k, 0],
                        new_min_flip=inversion[i, j, k, 0],
                        obs_flip_frames=int((inversion[i, j, k, 1:] > 0).sum()),
                    )
                )
                if j == 4:
                    dist = e.distances(xyz[i, j, k, -1, c.ca].astype(float), reference)
                    for r in range(3):
                        a = dist[r, qtest[r] * d >= 0.6].min()
                        b = dist[r, qtest[r] * d <= -0.6].min()
                        nearest.append(
                            dict(
                                path=i,
                                repeat=k,
                                replica=r + 2,
                                same_nm=a,
                                opposite_nm=b,
                                closer=int(a < b),
                            )
                        )
    rotated = rot.reshape(8, 8, 2, 2, 5)
    original = md_q[:, [0, 4], :, 1:]
    for k, z in enumerate(np.concatenate([original[None], rotated])):
        signed = z * dirs[:, None, None, None] * np.array([-1, 1])[None, :, None, None]
        ok = (signed.min(-1) > 0.1) & (signed[..., -1] >= 0.6)
        orientation.append(
            dict(
                rotation=k,
                pass_pairs=int(ok.all((1, 2)).sum()),
                max_abs_delta=np.max(abs(z - original)),
            )
        )
    for key, records in [
        ("paths", paths),
        ("nodes", nodes),
        ("nearest", nearest),
        ("orientations", orientation),
    ]:
        e.table(dest / f"{key}.csv", records)
    return logs, paths


def score(out, dest):
    dest.mkdir(exist_ok=False)
    md = project(out, dest)
    logs, paths = check(out, dest, dest)
    costs = c.read(out / "wall.json")["times"]
    for name, nodes in [("direct", [0]), ("internal", [1, 2, 3]), ("target", [4])]:
        costs[name] = {
            k: sum(r[k] for r in logs if r["node"] in nodes)
            for k in ["compute_s", "setup_s", "min_s", "md_s"]
        }
    costs["archive_s"] = sum(i["archive_s"] for i in c.read(out / "md.json")["ledger"])
    costs["audit_s"] = perf_counter() - START
    costs["all_s"] = costs["total"] + costs["audit_s"]
    summary = {
        k: sum(p[k] for p in paths)
        for k in ["new_endpoints", "new_monotone", "new_chirality", "accepted", "direct_hits"]
    }
    print(costs, summary, flush=True)
    c.dump(
        dest / "decision.json",
        dict(
            times=costs,
            summary=summary,
            mdtraj=md,
            numpy=np.__version__,
            speed=None,
            files={p.name: c.digest(p) for p in sorted(dest.iterdir())},
            program=c.digest(Path(__file__)),
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    cli.add_argument("dest", type=Path)
    a = cli.parse_args()
    score(a.out, a.dest)
