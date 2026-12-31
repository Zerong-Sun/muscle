"""Offline numerical replay of V15. No OpenMM import or energy evaluations."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
TOPO = HERE.parents[1] / "internal/data"
RT = 0.00831446261815324 * 320
ANGLES = np.arange(120)
SEED = 20261231


def isolated():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        sys.path.insert(0, str(HERE))
        for name in ("kernel15", "run15"):
            sys.modules.pop(name, None)
        import kernel15
        import run15

        return kernel15, run15


kernel, trial = isolated()


@pytest.fixture(scope="module")
def data():
    with np.load(RESULTS / "online.npz") as z:
        saved = dict(z)
    with np.load(RESULTS / "audit.npz") as z:
        saved["energy"] = z["energy"]
    with (RESULTS / "per_start.csv").open() as f:
        saved["rows"] = list(csv.DictReader(f))
    saved["cost"] = json.loads((RESULTS / "costs.json").read_text())
    saved["x"], saved["input_ca"] = trial.inputs()
    return saved


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_source_identity_and_shape(data):
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        expected, name = line.split()
        assert digest(HERE / name) == expected
    expected = {
        "online.npz": "a3739966b531d10c258e80d340a3ef4033adf7982fd59fd17973a58394ffc9f1",
        "audit.npz": "f831007641c9cf68530ae2453c70ed68b318bf4d6463aef73d2e03cd6641e9df",
        "per_start.csv": "ec6bc5323ce61b375e0862d3ddc106056001aef72d7f54bc65978d4a89c11fd1",
        "costs.json": "3922afe4611d4c7b6e52f25257e15ef27ab3ab5bc1e3a26960f7ba38076e120a",
    }
    assert {name: digest(RESULTS / name) for name in expected} == expected
    assert data["cost"]["source_sha256"] == {p.name: digest(p) for p in trial.FILES}
    assert (
        digest(TOPO / "1gcyA02.pdb")
        == "1a367797c91ec58e90e369c893f43600acffa0ed4eb82de02485b81ac2cd8f2a"
    )
    assert (
        digest(TOPO / "1gcyA02.bonds")
        == "fab70eba021291459384d9f9d168a984d747e0f110d53c86b825e34001a0bba0"
    )
    assert [r["id"] for r in data["rows"]] == ["A"] + [
        f"generate-{i}-{j}" for i in range(4) for j in range(4)
    ]
    for k, shape in {
        "x": (17, 797, 3),
        "draws": (17, 797, 3),
        "traces": (17, 64, 9),
        "energy": (17, 240),
        "bonds": (803, 2),
        "ca": (56,),
    }.items():
        assert data[k].shape == shape and np.isfinite(data[k]).all()
    np.testing.assert_array_equal(data["bonds"], np.loadtxt(TOPO / "1gcyA02.bonds", int))
    atoms = [
        line
        for line in (TOPO / "1gcyA02.pdb").read_text().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    np.testing.assert_array_equal(
        data["ca"], [i for i, a in enumerate(atoms) if a[12:16].strip() == "CA"]
    )
    np.testing.assert_array_equal(data["input_ca"], data["ca"])
    assert atoms[data["ca"][50]][17:21].strip() == "GLN"
    assert [atoms[i][12:16].strip() for i in data["axis"]] == ["CB", "CG"]
    assert all(
        atoms[i][22:26] == atoms[data["ca"][50]][22:26] for i in [*data["axis"], *data["moving"]]
    )
    assert data["cost"]["online_s"] >= sum(float(r["online_s"]) for r in data["rows"]) > 0
    assert data["cost"]["setup_s"] > 0 and data["cost"]["audit_s"] > 0


def weights(e):
    w = np.exp(-(e - e.min()) / RT)
    return w / w.sum()


def reference_q(e):
    # Build the three components independently, using a rotated row per source.
    coarse = np.roll(np.repeat(weights(e[::10]), 10), -5) / 10
    forward = np.exp(25 * np.cos(np.deg2rad(3 * (ANGLES - 4))))
    forward /= forward.sum()
    return np.stack([0.1 / 120 + 0.5 * coarse + 0.4 * np.roll(forward, i) for i in ANGLES])


def test_online_q_rejection_and_cache(data):
    rejected = changed = self_moves = 0
    for k, row in enumerate(data["rows"]):
        e = data["energy"][k, ::2]
        trace = data["traces"][k]
        q = reference_q(e)
        np.testing.assert_allclose(q, kernel.proposal(e[::10]), atol=5e-14, rtol=1e-12)
        assert np.all(q >= 0.1 / 120) and not np.allclose(q, q.T)
        seed = SEED + 1000 + k
        rng = np.random.default_rng(seed)
        state = 0
        evaluated = set(range(0, 120, 10))
        for i, j, ei, ej, fwd, back, loga, u, ok in trace:
            assert i == state and j == int(j)
            j = int(j)
            assert j == rng.choice(120, p=q[state])
            assert u == rng.random() and ei == e[state] and ej == e[j]
            np.testing.assert_allclose(
                [fwd, back], [q[state, j], q[j, state]], atol=5e-14, rtol=1e-12
            )
            expected = min(0.0, (ei - ej) / RT + np.log(q[j, state] / q[state, j]))
            assert loga == pytest.approx(expected, abs=1e-11, rel=1e-13)
            assert ok == int(u < np.exp(expected))
            evaluated.add(j)
            if ok:
                changed += int(state != j)
                self_moves += int(state == j)
                state = j
            else:
                rejected += 1
        cache = []

        def energy(index, values=e, calls=cache):
            calls.append(index)
            return values[index]

        final, replayed, n = kernel.draw(energy, seed)
        np.testing.assert_allclose(replayed, trace, atol=1e-11, rtol=1e-13)
        assert final == state == int(row["angle_bin"])
        assert n == len(cache) == len(evaluated) == int(row["energies"]) and set(cache) == evaluated
        assert trace[:, -1].sum() == int(row["accepted"])
    assert (rejected, changed, self_moves) == (523, 508, 57)


def test_bonds_preserved_on_both_grids_and_online_draws(data):
    b, g = data["axis"]
    moving = data["moving"]
    rot = (b, g, moving)
    i, j = data["bonds"].T
    fixed = np.setdiff1d(np.arange(797), moving)
    assert np.all(np.isin(data["ca"], fixed))
    for x, draw, row in zip(data["x"], data["draws"], data["rows"], strict=True):
        orbit = np.stack([trial.rotate(x, rot, angle) for angle in np.arange(240) * np.pi / 120])
        np.testing.assert_allclose(orbit[2 * int(row["angle_bin"])], draw, rtol=0, atol=1e-13)
        np.testing.assert_array_equal(draw[fixed], x[fixed])
        lengths = np.linalg.norm(x[i] - x[j], axis=-1)
        diff = np.linalg.norm(orbit[:, i] - orbit[:, j], axis=-1) - lengths
        assert np.max(np.abs(diff)) < 1e-13
        np.testing.assert_allclose(
            np.linalg.norm(draw[i] - draw[j], axis=-1), lengths, rtol=0, atol=1e-13
        )


def simulated_tv(p, pi, seed):
    cdf = p.cumsum(axis=1)
    cdf[:, -1] = 1.0
    chain = np.zeros(8, int)
    counts = np.zeros(120, int)
    for step, u in enumerate(np.random.default_rng(seed).random((2304, 8))):
        chain = np.fromiter(
            (cdf[i].searchsorted(v, side="right") for i, v in zip(chain, u, strict=True)), int
        )
        if step >= 256:
            np.add.at(counts, chain, 1)
    assert counts.sum() == 8 * 2048
    return np.abs(counts / counts.sum() - pi).sum() / 2


def test_all_operator_statistics_and_missing_reverse_control(data):
    for k, row in enumerate(data["rows"]):
        full = data["energy"][k]
        e = full[::2]
        pi = weights(e)
        q = reference_q(e)
        phases = np.exp(1j * np.deg2rad(1.5 * np.arange(240)))
        delta = abs(pi @ phases[::2] - weights(full) @ phases)
        assert int(row["underflow"]) == np.sum(pi == 0)
        assert float(row["grid_delta"]) == pytest.approx(delta, abs=1e-12)
        for tag in ("raw", "energy", "mh"):
            if tag == "raw":
                p = q.copy()
            else:
                loga = (e[:, None] - e[None, :]) / RT
                if tag == "mh":
                    loga += np.log(q.T / q)
                p = q * np.exp(np.minimum(loga, 0))
                np.fill_diagonal(p, 0)
                np.fill_diagonal(p, 1 - p.sum(axis=1))
                np.testing.assert_allclose(
                    p, kernel.operator(-e / RT, q, reverse=tag == "mh"), atol=1e-12, rtol=0
                )
            assert p.min() >= -1e-14
            np.testing.assert_allclose(p.sum(axis=1), 1.0, atol=1e-13, rtol=0)
            flow = pi[:, None] * p
            balance = np.max(abs(flow - flow.T))
            tv = abs(flow.sum(axis=0) - pi).sum() / 2
            if tag == "mh":
                assert max(balance, tv) < 1e-10
            else:
                assert min(balance, tv) > 1e-4
            for metric, value in (
                ("balance", balance),
                ("tv", tv),
                ("sample_tv", simulated_tv(p, pi, SEED + k)),
            ):
                assert float(row[f"{tag}_{metric}"]) == pytest.approx(
                    value, rel=1.0e-12, abs=2.0e-14
                )
        for key, v in kernel.evaluate(full, k).items():
            assert float(row[key]) == pytest.approx(v, rel=1.0e-12, abs=2.0e-14)


@pytest.mark.parametrize("bad", [np.inf, -np.inf, np.nan])
def test_fail_closed_for_nonfinite_energy_and_probabilities(bad):
    with pytest.raises(ValueError):
        kernel.proposal(np.full(12, bad))
    with pytest.raises(ValueError):
        kernel.draw(lambda _: bad, SEED)
    with pytest.raises(ValueError):
        kernel.draw(lambda j: 0.0 if j % 10 == 0 else bad, SEED)
    with pytest.raises(ValueError):
        kernel.operator([bad, 0.0], np.full((2, 2), 0.5))
    with pytest.raises(ValueError):
        kernel.operator([1.0, 0.0], [[bad, 0.5], [0.5, 0.5]])
    with pytest.raises(ValueError):
        kernel.operator([1.0, 0.0], [[1.0, 0.0], [0.5, 0.5]])


def test_posthoc_distribution_after_online_budget(data):
    """Explore the 64-attempt law; these are diagnostics, not acceptance gates."""
    distances = []
    for full in data["energy"]:
        e = full[::2]
        pi = weights(e)
        transition = kernel.operator(-(e - e.min()) / RT, reference_q(e))
        law = np.eye(120)[0]
        path = []
        for _ in range(256):
            law = law @ transition
            path.append(np.abs(law - pi).sum() / 2)
        np.testing.assert_allclose(
            path[63], np.abs(np.linalg.matrix_power(transition, 64)[0] - pi).sum() / 2, atol=1e-13
        )
        distances.append(path)
    tv = np.asarray(distances)
    # Starting at grid point 0; this is not a bound for other initial states.
    assert np.all(np.diff(tv, axis=1) < 1e-12)
    assert np.argmax(tv[:, 63]) == 0
    assert np.median(tv[:, 63]) == pytest.approx(5.528122812218435e-10, abs=1e-13)
    assert tv[0, 63] == pytest.approx(0.04304989162083862, abs=1e-13)
    assert (tv[:, 63] > 0.01).sum() == 1
    assert np.flatnonzero(tv.max(axis=0) < 0.01)[0] + 1 == 98
    assert np.flatnonzero(tv.max(axis=0) < 0.001)[0] + 1 == 152
