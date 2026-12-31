"""Recreate all per-frame tables and paired summaries from the numerical archives."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from time import perf_counter

START = perf_counter()

import coordinates as c  # noqa: E402
import numpy as np  # noqa: E402
import quality as q  # noqa: E402
import run  # noqa: E402

sys.path.insert(0, str(c.FAMILY / "v7"))
import evaluate as e  # noqa: E402

V7 = c.FAMILY / "v7/results/2026-12-30/V7"
V12 = c.FAMILY / "v12/results/2026-12-30/V12"


def read(p):
    return json.loads(p.read_text())


def baseline(path):
    with (path / "analysis/paths.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    return [
        dict(
            ends=int(r["new_endpoints"] == "True"),
            mono=int(r["new_monotone"] == "True"),
            accepted=int(r["accepted"] == "True"),
        )
        for r in rows
    ]


def archive(out):
    wall = read(out / "wall.json")
    assert run.digest(out / "md.json") == wall["md_hash"]
    if "freeze" in wall:
        assert run.digest(out / "freeze.json") == wall["freeze"]
        assert run.digest(out / "proposal.json") == wall["proposal"]
        freeze = read(out / "freeze.json")
        assert freeze["seed"] == 409331
        for key, sha in freeze["lock"].items():
            assert run.digest(c.HERE / key) == sha
    contract = read(out / "proposal.json")
    assert run.digest(out / "bridges.npz") == contract["archive"]
    with np.load(out / "bridges.npz") as data:
        raw, dirs = data["raw"], data["direction"]
        if "freeze" in wall:
            assert run.digest(c.V9 / "bridges.npz") == contract["source"]
            with np.load(c.V9 / "bridges.npz") as ref:
                np.testing.assert_array_equal(data["conditions"], ref["raw"][:, [0, 4]])
                np.testing.assert_array_equal(data["direction"], ref["direction"])
            np.testing.assert_array_equal(raw[:, 0], data["conditions"][:, 0])
            assert sorted((x["path"], x["node"]) for x in contract["rows"]) == list(
                (i, j) for i in range(8) for j in range(1, 5)
            )
    states = []
    logs = []
    for i, block in enumerate(read(out / "md.json")["ledger"]):
        src = out / f"path{i}.npz"
        assert block["path"] == i and run.digest(src) == block["sha"]
        with np.load(src) as z:
            states.append(z["xyz"])
            assert np.isfinite(z["energy"]).all()
        for row in block["rows"]:
            j, k = row["node"], row["repeat"]
            expected = 409331 + 1000 * i + 100 * j + 2 * k
            assert row["velocity_seed"] == expected + 1 and row["thermostat_seed"] == expected
            assert i == row["path"] and not row["error"] and row["weight"] == 1 / 16
            logs.append(row)
    xyz = np.array(states)
    assert sorted((r["path"], r["node"], r["repeat"]) for r in logs) == list(np.ndindex(8, 5, 2))
    assert xyz.shape == (8, 5, 2, 6, 799, 3) and raw.shape == (8, 5, 799, 3)
    assert np.isfinite(raw).all() and np.isfinite(xyz).all()
    return raw, dirs, xyz, logs


def encode(out, dest):
    import mdtraj as md

    sys.path.insert(0, str(c.FAMILY / "v7"))
    from score import features

    meta = c.FRONTIER / "b1/v2/physical/inputs/starts.json"
    top = md.Topology()
    chain = top.add_chain()
    idx = -1
    for name, j, label, s in read(meta)["atoms"]:
        if idx != j:
            residue = top.add_residue(label, chain)
            idx = j
        top.add_atom(name, md.element.get_by_symbol(s), residue)
    assert [(x.name, x.element.symbol) for x in top.atoms] == [
        (line[12:16].strip(), line[76:78].strip()) for line in c.LINES
    ]
    raw, _, xyz, _ = archive(out)
    vectors = np.concatenate([raw.reshape(-1, 799, 3), xyz.reshape(-1, 799, 3)])
    encoded = features(vectors * 10, top)
    np.savez_compressed(dest / "features.npz", g=encoded)
    return md.__version__


def status(x):
    return [q.inspect(frame) for frame in x.reshape(-1, 799, 3)]


def combine(rows, endpoints, monotone):
    clean = all(not r["ca_flips"] for r in rows)
    geom = all(r["geometry_ok"] for r in rows)
    ha = all(not r["ha_flips"] for r in rows)
    accepted = geom and endpoints and monotone
    return dict(
        endpoints=int(endpoints),
        monotone=int(monotone),
        chirality=int(clean),
        geometry_ok=int(geom),
        accepted=int(accepted),
        old_rule=int(clean and endpoints and monotone),
        ha_ok=int(ha),
        with_ha=int(ha and accepted),
        nonplanar_frames=sum(r["omega_nonplanar"] > 0 for r in rows),
        near_frames=sum(r["near_022"] > 0 for r in rows),
        thr_bad_frames=sum(r["thr_cb_flips"] > 0 for r in rows),
    )


def regrade(out):
    x, dirs, y, _ = archive(out)
    old = baseline(out)
    result = []
    for i, d in enumerate(dirs):
        rows = status(x[i]) + status(y[i])
        v = old[i]
        decision = combine(rows, v["ends"], v["mono"])
        assert decision["old_rule"] == v["accepted"]
        result.append(dict(version=out.name, path=i, direction=d, **decision))
    return result


def replay(out, archive_dir, dest):
    raw, dirs, md, logs = archive(out)
    with np.load(archive_dir / "features.npz") as data:
        g = data["g"]
    assert g.shape == (520, 96)
    model = e.c.model()
    obs = g / e.SCALE @ model["weight"] + model["offset"]
    assert np.isfinite(obs).all()
    raw_q, md_q = obs[:40].reshape(8, 5), obs[40:].reshape(8, 5, 2, 6)
    refpath = V7 / "analysis/reference.npz"
    assert run.digest(refpath) == read(V7 / "analysis/decision.json")["files"][refpath.name]
    with np.load(refpath) as data:
        reference = data["ca_nm"][2:].astype(float)
    qtest = e.projection()[2:]
    paths, interface, diagnostics, nearest, comparisons = [], [], [], [], []
    with np.load(out / "bridges.npz") as data:
        seed, conditions = data["seed"], data["conditions"]
    for i, d in enumerate(dirs):
        current = []
        for j in range(5):
            for stage, x in [("seed", seed[i, j])] + (
                [("condition", conditions[i, j // 4])] if j in (0, 4) else []
            ):
                diagnostics.append(
                    dict(path=i, node=j, repeat=-1, frame=-1, stage=stage, **q.inspect(x))
                )
            current.append(
                dict(
                    path=i,
                    node=j,
                    repeat=-1,
                    frame=-1,
                    stage="raw",
                    q=raw_q[i, j],
                    direction=d,
                    time_ps="",
                    weight="",
                    **q.inspect(raw[i, j]),
                )
            )
            for k, t in np.ndindex(2, 6):
                current.append(
                    dict(
                        path=i,
                        node=j,
                        repeat=k,
                        frame=t,
                        stage=q.STAGES[t],
                        q=md_q[i, j, k, t],
                        direction=d,
                        time_ps=q.clocks(t),
                        weight=1 / 16,
                        **q.inspect(md[i, j, k, t]),
                    )
                )
            if j == 4:
                for k, x in enumerate([raw[i, j], *md[i, j, :, -1]], -1):
                    dist = e.distances(x[c.CA].astype(float), reference)
                    shift = e.distances(x[c.CA].astype(float), conditions[i, 1, c.CA].astype(float))
                    for r in range(3):
                        same = dist[r, qtest[r] * d >= 0.6].min()
                        other = dist[r, qtest[r] * d <= -0.6].min()
                        nearest.append(
                            dict(
                                path=i,
                                direction=d,
                                repeat=k,
                                replica=r + 2,
                                same_nm=same,
                                opposite_nm=other,
                                target_shift_nm=shift,
                                closer=int(same < other),
                            )
                        )
        interface.extend(current)
        start, hits = e.classify(md_q[i, 0], -d)
        end, _ = e.classify(md_q[i, 4], d)
        increments = np.diff(md_q[i, :, :, -1], axis=0) * d
        result = combine(current, start.all() and end.all(), (increments >= 0).all())
        paths.append(
            dict(
                path=i,
                direction=d,
                **result,
                min_step=float(increments.min()),
                source_ok=int(start.all()),
                target_ok=int(end.all()),
                direct_hits=int(hits.sum()),
            )
        )
        comparisons.append(dict(version=out.name, path=i, direction=d, **result))
    controls = regrade(c.V9) + regrade(V12)
    totals = []
    for phase in ["condition", "seed", *q.STAGES[:2], "raw", "observed", "last"]:
        rows = [
            r
            for r in interface + diagnostics
            if (r["frame"] == 5 if phase == "last" else r["stage"] == phase)
        ]
        totals.append(
            dict(
                stage=phase,
                frames=len(rows),
                geometry_failed=sum(not r["geometry_ok"] for r in rows),
                hand_failures=sum(bool(r["ca_flips"]) for r in rows),
                ha_failures=sum(bool(r["ha_flips"]) for r in rows),
                ha_cb_same_side=sum(bool(r["ha_cb_same_side"]) for r in rows),
                bad_peptide_frames=sum(bool(r["bad_peptides"]) for r in rows),
                bad_bond_frames=sum(bool(r["bad_bonds"]) for r in rows),
                clashed_frames=sum(bool(r["clashes"]) for r in rows),
                clash_pairs=sum(r["clashes"] for r in rows),
                nonplanar_frames=sum(bool(r["omega_nonplanar"]) for r in rows),
                min_peptide_nm=min(r["peptide_min_nm"] for r in rows),
                max_peptide_nm=max(r["peptide_max_nm"] for r in rows),
            )
        )
    for key, items in [
        ("interface", interface),
        ("seeds", diagnostics),
        ("paths", paths),
        ("nearest", nearest),
        ("summary", totals),
        ("same_criteria", controls + comparisons),
    ]:
        e.table(dest / f"{key}.csv", items)
    return logs, paths


def analyze(out, dest):
    dest.mkdir(exist_ok=False)
    mdtraj = encode(out, dest)
    projected = perf_counter()
    logs, paths = replay(out, dest, dest)
    times = read(out / "wall.json")["times"]
    for name, nodes in [("source", [0]), ("middle", [1, 2, 3]), ("target", [4])]:
        times[name] = {
            key: sum(x[key] for x in logs if x["node"] in nodes)
            for key in ("setup_s", "min_s", "md_s", "compute_s")
        }
    times["archive_s"] = sum(x["archive_s"] for x in read(out / "md.json")["ledger"])
    times["encode_s"] = projected - START
    times["audit_s"] = perf_counter() - START
    times["conditional_total_s"] = times["total"] + times["audit_s"]
    summary = {
        k: sum(row[k] for row in paths)
        for k in (
            "endpoints",
            "monotone",
            "chirality",
            "geometry_ok",
            "accepted",
            "with_ha",
            "old_rule",
            "direct_hits",
        )
    }
    files = {p.name: run.digest(p) for p in sorted(dest.iterdir())}
    lock = {
        k: run.digest(c.HERE / k)
        for k in [
            "assess.py",
            "quality.py",
            "../v7/evaluate.py",
            "../v7/score.py",
            "../../b1/v1/features.py",
        ]
    }
    run.save(
        dest / "decision.json",
        dict(
            times=times,
            summary=summary,
            files=files,
            scripts=lock,
            mdtraj=mdtraj,
            numpy=np.__version__,
            speed=None,
            kinetics=False,
            equilibrium=False,
        ),
    )
    print(times, summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    analyze(args.out, args.dest)
