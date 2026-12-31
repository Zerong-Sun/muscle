"""Replay the frozen V18 experiment using NumPy and SciPy, without OpenMM."""

import csv
import hashlib
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
DATA = HERE / "results"


def read(name):
    return json.loads((DATA / name).read_text())


@pytest.fixture
def study(monkeypatch):
    # Other versioned studies use the same bare module names, notably report.py.
    monkeypatch.setattr(sys, "path", [str(HERE), *sys.path])
    names = ("study18", "backbone18", "trial16", "semimarkov", "collective", "report")
    saved = {k: sys.modules.pop(k) for k in names if k in sys.modules}
    try:
        run = importlib.import_module("study18")
        chain = importlib.import_module("backbone18").Chain()
        yield run, chain
    finally:
        for name in names:
            sys.modules.pop(name, None)
        sys.modules.update(saved)


def test_frozen_sources_and_development(study):
    run, _ = study
    import backbone18
    import semimarkov

    freeze = read("freeze.json")
    assert run.digest(DATA / "freeze.json") == (
        "8b6ca4a5e28333da6f79458b5dcf3372e326f89f375d240bb51545e93e67a149"
    )
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        sha, name = line.split()
        assert run.digest(HERE / name) == freeze[name] == sha
    for version, name in [(15, "kernel15.py"), (16, "trial16.py"), (17, "semimarkov.py")]:
        assert run.digest(HERE.parent / f"v{version}" / name) == freeze[name]
    dev = read("development.json")
    assert dev["edges_hash"] == run.digest(backbone18.EDGES)
    refs = semimarkov.load_refs()[:2]
    assert dev["train_sha"] == hashlib.sha256(refs.tobytes()).hexdigest()
    assert dev["model"] == semimarkov.fit_reference()


def test_all_backbone_derivatives_and_bond_lengths(study):
    _, c = study
    assert c.axis.shape == (111, 3)
    assert c.targets.shape == (33, 2)
    np.testing.assert_allclose(c.mapping(np.zeros(111)), c.x, atol=1e-13)
    rng = np.random.default_rng(2)
    a = rng.normal(0, 0.02, 111)
    prior = rng.normal(0, 0.07, 111)
    x = c.mapping(a)
    np.testing.assert_allclose(c.dist(x, c.bonds), c.dist(c.x, c.bonds), atol=1e-12, rtol=0)
    loss, gradient = c.loss(a, 0.70, prior)
    assert np.isfinite(loss) and gradient.shape == a.shape
    h = 2e-6
    numeric = [
        (c.loss(a + e, 0.70, prior)[0] - c.loss(a - e, 0.70, prior)[0]) / (2 * h)
        for e in h * np.eye(len(a))
    ]
    np.testing.assert_allclose(gradient, numeric, atol=2e-6, rtol=1e-6)


def test_raw_and_relaxed_geometry(study):
    _, c = study
    records = read("geometry.json")["candidates"]
    valid = []
    with np.load(DATA / "paths.npz") as z:
        angles, paths = z["angles"], z["paths"]
        assert angles.shape == (16, 111) and paths.shape == (16, 5, 797, 3)
        np.testing.assert_array_equal(z["axes"], c.pairs)
        np.testing.assert_array_equal(z["ca"], c.ca)
        assert abs(angles).max() <= 0.42
        for i, (a, path, rec) in enumerate(zip(angles, paths, records, strict=True)):
            assert (rec["block"], rec["slot"]) == divmod(i, 4)
            for t, x, saved in zip(np.linspace(0, 1, 5), path, rec["nodes"], strict=True):
                np.testing.assert_allclose(c.mapping(t * a), x, atol=1e-12, rtol=0)
                assert c.check(x) == pytest.approx(saved, abs=1e-12)
            if all(n["ok"] for n in rec["nodes"]):
                valid.append(i)
    assert valid == [i for i in range(16) if i % 4 != 3]
    with np.load(DATA / "corrected.npz") as z:
        assert z["ids"].tolist() == valid
        for key in ("relaxed", "starts"):
            x = z[key]
            assert x.shape == (12, 797, 3) and np.isfinite(x).all()
            assert all(c.check(row)["ok"] for row in x)
    mirrored = c.x.copy()
    ca, _, _, ha = c.hands[1]
    mirrored[ha] = 2 * mirrored[ca] - mirrored[ha]
    assert c.check(mirrored)["flips"] == 1 and not c.check(mirrored)["ok"]


def test_mh_reverse_probabilities_rejections_and_final_coordinates(study):
    import kernel15 as kernel

    ledger = read("mh.json")
    with np.load(DATA / "corrected.npz") as z:
        assert z["logs"].shape == (12, 64, 9)
        b, g = z["axis"]
        idx = z["moving"]
        for k, trace, base, start, row in zip(
            z["ids"], z["logs"], z["relaxed"], z["starts"], ledger, strict=True
        ):
            assert row["id"] == k and np.isfinite(trace).all()
            i, j, ei, ej, forward, reverse, loga, u, accepted = trace.T
            assert i[0] == 0 and (forward > 0).all() and (reverse > 0).all()
            raw = (ei - ej) / kernel.RT
            expected = np.minimum(0, raw + np.log(reverse) - np.log(forward))
            np.testing.assert_allclose(loga, expected, atol=1e-10, rtol=0)
            assert not np.allclose(loga, np.minimum(0, raw))
            take = u < np.exp(expected)
            assert take.any() and not take.all()
            np.testing.assert_array_equal(take, accepted)
            after = np.where(take, j, i)
            np.testing.assert_array_equal(i[1:], after[:-1])
            np.testing.assert_array_equal(ei[1:], np.where(take, ej, ei)[:-1])
            assert row["energy_calls"] == len(set(j) | set(kernel.PILOT))
            assert row["angle"] == after[-1]
            axis = base[g] - base[b]
            rot = Rotation.from_rotvec(
                axis / np.linalg.norm(axis) * (after[-1] * 2 * np.pi / kernel.N)
            )
            expected_xyz = base.copy()
            expected_xyz[idx] = base[g] + rot.apply(base[idx] - base[g])
            np.testing.assert_allclose(start, expected_xyz, atol=1e-12, rtol=0)


def test_screen_and_randomization_before_reveal(study, monkeypatch):
    run, _ = study
    load = np.load

    def guarded(file, *args, **kwargs):
        assert Path(file).name not in {"deep.npz", "direct.npz"}
        return load(file, *args, **kwargs)

    monkeypatch.setattr(np, "load", guarded)
    screen = run.screen(DATA)
    assert screen == read("screen.json")
    d = run.decide(DATA)
    assert d == read("allocation.json")
    records = {r["id"]: r for r in d["records"]}
    assert sorted(records) == screen["selected"]
    assert len(d["selected"]) == 8 and len(d["blocks"]) == 4
    for b in d["blocks"]:
        p = np.array(b["probability"])
        groups = np.array(b["groups"])
        assert (p >= 0.25 / len(p)).all() and p.sum() == pytest.approx(1)
        assert set(groups[b["draw"]]) <= set(d["selected"])
        for i in np.unique(groups):
            row = records[i]
            assert not row["forecast"]["supported"]
            assert row["included"] == (i in d["selected"])
            assert row["p"] == pytest.approx(p[(groups == i).any(axis=1)].sum())


def test_paired_launches_and_recorded_coordinates(study):
    run, c = study
    with np.load(DATA / "corrected.npz") as z:
        starts = dict(zip(z["ids"], z["starts"][:, c.ca], strict=True))
    streams = {}
    for arm in ("pilot", "deep", "direct"):
        info = read(f"{arm}.json")
        decision = "screen.json" if arm == "pilot" else "allocation.json"
        assert info["decision"] == run.digest(DATA / decision)
        ids = read(decision)["selected"]
        phases = (0,) if arm == "pilot" else (1, 2)
        jobs = [(i, j) for i in ids for j in phases]
        assert [(r["id"], r["phase"]) for r in info["shots"]] == jobs
        streams[arm] = [(r["velocity"], r["noise"]) for r in info["shots"]]
        with np.load(DATA / f"{arm}.npz") as z:
            paths = z["paths"]
            assert z["ids"].tolist() == ids
            assert paths.shape == (len(jobs), 3 if arm == "pilot" else 11, 56, 3)
            assert np.isfinite(paths).all() and np.isfinite(z["thermo"]).all()
            np.testing.assert_array_equal(paths[:, -1], z["ends"][:, c.ca])
            for (i, _), x in zip(jobs, paths[:, 0], strict=True):
                ref = starts[i] if arm != "direct" else paths[0, 0]
                np.testing.assert_allclose(x, ref, atol=1e-7, rtol=0)
    assert streams["deep"] == streams["direct"]
    assert len(set(np.ravel(streams["pilot"] + streams["deep"]))) == 56


@pytest.mark.parametrize("arm", ["direct", "deep"])
def test_replay_scores_and_weights(study, arm):
    run, _ = study
    rows, summary = run.score(DATA, arm)
    assert summary == pytest.approx(read(f"score-{arm}.json"), abs=1e-12)
    with (DATA / f"score-{arm}.csv").open() as f:
        for r, recorded in zip(rows, csv.DictReader(f), strict=True):
            assert r.keys() == recorded.keys()
            assert recorded["arm"] == r["arm"] == arm
            for name, value in r.items():
                if name != "arm":
                    assert value == pytest.approx(float(recorded[name]), abs=1e-12)
    assert summary["pass_1155"] == summary["pass_1185"] == 0
    assert [r["id"] for r in rows if r["local"]] == ([2, 14] if arm == "deep" else [])
    if arm == "deep":
        for k in ("local", "pass_1155", "pass_1185"):
            assert summary["ht_" + k] == pytest.approx(sum(r[k] / r["p"] for r in rows) / 16)


def test_timing_ledger():
    costs = read("costs.json")
    stages = ("geometry", "correct", "screen", "pilot", "decide", "deep", "score-deep")
    assert all(v > 0 for v in costs.values())
    assert costs["joint_s"] >= sum(costs[k] for k in stages)
    assert costs["direct_s"] == pytest.approx(costs["direct"] + costs["score-direct"])
    assert costs["total_s"] >= costs["joint_s"] + costs["direct_s"]
