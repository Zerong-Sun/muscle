"""Offline checks of V20's physical ledger and the paired V19 randomization."""

import csv
import hashlib
import importlib
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
SEED = 2026123119
RT = 0.00831446261815324 * 320


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def study():
    names = ("torsion20", "run20", "backbone18", "transport19")
    saved = {k: sys.modules.pop(k) for k in names if k in sys.modules}
    previous = sys.path
    sys.path = [str(HERE), *previous]
    try:
        run = importlib.import_module("run20")
        yield run, run.m.source(), records(OUT / "audit.csv")
    finally:
        sys.path = previous
        for key in names:
            sys.modules.pop(key, None)
        sys.modules.update(saved)


def test_freeze_and_inputs(study):
    _, data, _ = study
    for folder in (HERE, HERE.parent / "v19"):
        for line in (folder / "protocol.sha256").read_text().splitlines():
            sha, name = line.split()
            assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == sha
    ca, xs, anchors, theta, axes, bonds, depth, start = data
    assert xs.shape == (41, 797, 3) and ca.shape == (56,)
    assert axes.shape == (111, 2) and bonds.shape == (803, 2)
    assert np.unique(depth).tolist() == list(range(112))
    np.testing.assert_array_equal(xs[32:], anchors)
    with np.load(HERE.parent / "v18/results/paths.npz") as z:
        np.testing.assert_array_equal(theta, z["angles"][[1, 2, 5, 6, 9, 10, 13, 14]])
        np.testing.assert_array_equal(axes, z["axes"])
    for n, arm in enumerate(("direct", "deep")):
        with np.load(HERE.parent / "v18/results" / (arm + ".npz")) as z:
            np.testing.assert_array_equal(xs[n * 16 : (n + 1) * 16], z["ends"])
    with np.load(OUT / "potentials.npz") as z:
        assert z["energy"].shape == (41, 2, 8, 2) and np.isfinite(z["energy"]).all()
        np.testing.assert_allclose(start, z["start"], rtol=0, atol=1e-7)


def test_invalid_axes_rejected(study):
    run, _, _ = study
    for bonds, axes in [
        ([(0, 1)], [(0, 2)]),
        ([(0, 1), (1, 2), (2, 0)], [(0, 1)]),
        ([(0, 1), (0, 2)], [(0, 1), (0, 2)]),
    ]:
        with pytest.raises(ValueError):
            run.m.depth_index(3, bonds, axes)


def test_equivariance_and_serial_torsions(study):
    run, (_, xs, _, angles, axes, _, depth, _), _ = study
    R = Rotation.from_rotvec([0.02, 0.41, -0.6])
    shift = np.array([0.1, -0.3, 1.2])
    for x, theta in zip(xs[:8], angles, strict=True):
        y = run.m.turn(x, axes, depth, theta)
        serial = x.copy()
        for j, (a, b) in enumerate(axes):
            v = serial[b] - serial[a]
            rot = Rotation.from_rotvec(theta[j] * v / np.linalg.norm(v))
            sub = depth > j
            serial[sub] = serial[a] + rot.apply(serial[sub] - serial[a])
        np.testing.assert_allclose(y, serial, atol=1e-11, rtol=0)
        rotated = run.m.turn(R.apply(x) + shift, axes, depth, theta)
        np.testing.assert_allclose(rotated, R.apply(y) + shift, atol=1e-11, rtol=0)


def probability(x, ca, anchors):
    distances = np.mean(np.sum((x[ca] - anchors[:, ca]) ** 2, axis=-1), axis=1)
    w = np.exp(-distances / (2 * 0.12**2))
    weights = np.column_stack((np.full(8, w[0]), w[1:]))
    return (0.10 / 16 + 0.90 * weights / weights.sum()) / 2


def test_all_moves_match_v19_draws_and_preserve_all_bonds(study):
    run, data, rows = study
    ca, xs, anchors, _, axes, bonds, depth, _ = data
    original = records(HERE.parent / "v19/results/proposals.csv")
    assert run.m.prev.SEED == SEED
    assert run.m.prev.SCALES == (0.01, 1.0)
    rng = np.random.default_rng(SEED)
    a, b = bonds.T
    for row, v19, move, idx in zip(
        rows, original, run.m.moves(data), np.ndindex(41, 2, 8, 2), strict=True
    ):
        key, x, y, delta, q, r, pick, u = move
        assert key == idx
        t, s, k, d = idx
        if (s, k, d) == (0, 0, 0):
            p = probability(xs[t], ca, anchors)
            sampled = int(rng.choice(32, p=np.tile(p.ravel(), 2)))
            coin = rng.random()
        for field in ("frame", "arm", "scale", "channel", "source", "pick"):
            assert row[field] == v19[field]
        assert row["sign"] == v19["direction"]
        assert q == float(v19["forward"]) == float(row["forward"])
        assert q == pytest.approx(p[k, d], abs=1e-14)
        assert r == pytest.approx(probability(y, ca, anchors)[k, 1 - d], abs=1e-14)
        assert pick == bool(int(row["pick"])) == (s * 16 + k * 2 + d == sampled)
        assert u == coin
        if pick:
            assert coin == float(v19["u"])
        np.testing.assert_allclose(run.m.turn(y, axes, depth, -delta), x, atol=1e-9, rtol=0)
        np.testing.assert_allclose(
            np.linalg.norm(x[a] - x[b], axis=1),
            np.linalg.norm(y[a] - y[b], axis=1),
            atol=1e-9,
            rtol=0,
        )


def test_every_audit_row_and_rejection_state(study):
    run, (_, xs, _, _, _, _, _, start), rows = study
    replay, after = run.evaluate(OUT)
    assert len(rows) == 1312
    with np.load(OUT / "potentials.npz") as z:
        energy = z["energy"].ravel()
    for i, (actual, row) in enumerate(zip(replay, rows, strict=True)):
        assert actual.keys() == row.keys()
        for key, v in actual.items():
            if isinstance(v, (bool, str)):
                assert str(v) == row[key]
            else:
                assert float(v) == pytest.approx(float(row[key]), abs=1e-12, rel=1e-12)
        assert actual["flow_error"] < 1e-10
        delta = energy[i] - start[i // 32]
        alpha = min(0, -delta / RT + np.log(float(row["reverse"]) / float(row["forward"])))
        assert float(row["log_accept"]) == pytest.approx(alpha, abs=1e-10, rel=1e-12)
    with np.load(OUT / "draws.npz") as z:
        np.testing.assert_allclose(z["after"], after, atol=1e-11, rtol=0)
    for t, x in enumerate(xs):
        group = rows[32 * t : 32 * (t + 1)]
        (chosen,) = [r for r in group if r["pick"] == "1"]
        if chosen["accept"] == "0":
            np.testing.assert_array_equal(x, after[t])
        else:
            assert chosen["scale"] == "0.01" and not np.array_equal(x, after[t])


def cross_key(r):
    return tuple(int(r[k]) for k in ("frame", "channel", "sign"))


def test_crossing_counts_and_actual_picks(study):
    _, _, rows = study
    off = [r for r in rows if r["arm"] != "anchor"]
    flips = [r for r in off if int(r["source"]) * int(r["target"]) == -1]
    assert len(flips) == 35 and all(r["scale"] == "1.0" for r in flips)
    assert sum(r["arm"] == "direct" for r in flips) == 32
    assert {cross_key(r) for r in flips if r["pick"] == "1"} == {(6, 3, 1)}
    assert all(r["accept"] == "0" for r in flips)
    assert sum(int(r["accept"]) for r in off) == 5
    assert {cross_key(r) for r in flips if r["ok"] == "True"} == {(6, 6, 1), (11, 5, 1)}
    assert sum(int(r["clashes"]) > 0 for r in flips) == 33
    assert max(float(r["log_accept"]) for r in flips) == pytest.approx(-25614.312684189423)


def test_all_component_sums_and_nearest_nonexception_pairs(study):
    run, (_, xs, _, angles, axes, bonds, depth, _), rows = study
    changes = {
        cross_key(r): r
        for r in rows
        if int(r["frame"]) < 32
        and r["scale"] == "1.0"
        and int(r["source"]) * int(r["target"]) == -1
    }
    components = records(OUT / "components.csv")
    assert len(components) == 35 and set(changes) == {cross_key(r) for r in components}
    lines = [
        s
        for s in (HERE.parents[1] / "internal/data/1gcyA02.pdb").read_text().splitlines()
        if s.startswith(("ATOM", "HETATM"))
    ]
    graph = [set() for _ in lines]
    for i, j in bonds:
        graph[i].add(j)
        graph[j].add(i)
    # The ff14SB nonbonded exceptions cover all pairs at graph distance <= 3.
    excluded = [{i} for i in range(len(lines))]
    for _ in range(3):
        excluded = [nodes.union(*(graph[i] for i in nodes)) for nodes in excluded]
    terms = (
        "HarmonicBondForce",
        "PeriodicTorsionForce",
        "NonbondedForce",
        "CMMotionRemover",
        "HarmonicAngleForce",
        "GBSAOBCForce",
    )
    for row in components:
        key = cross_key(row)
        total = math.fsum(float(row[name]) for name in terms)
        assert total == pytest.approx(float(changes[key]["delta"]), rel=1e-7, abs=1e-5)
        t, k, sign = key
        y = run.m.turn(xs[t], axes, depth, sign * angles[k])
        d, i, j = min(
            (np.linalg.norm(y[i] - y[j]), i, j)
            for i, j in cKDTree(y).query_pairs(0.13)
            if j not in excluded[i]
        )
        assert float(row["nm"]) == pytest.approx(d, abs=1e-12)
        for n, label in ((i, "first"), (j, "second")):
            assert lines[n][12:16].strip() == row[label].split(".")[1]
        assert int(row["has_H"]) == any(lines[n][76:78].strip() == "H" for n in (i, j))
        if changes[key]["ok"] == "True":
            assert (i, j) in {(552, 795), (552, 796)}
            assert row["first"] == "PHE41.CE1" and row["second"] in ("NME57.HT2", "NME57.HT3")
