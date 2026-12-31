"""Offline tests for low-rank targets, stratification, pulse decisions and MD readout."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
sys.path.insert(0, str(HERE))
import motion26 as m  # noqa: E402
import study26 as study  # noqa: E402

sys.path.insert(0, str(HERE.parent / "v23"))
import pulse23 as pulse  # noqa: E402


def read(name):
    return json.loads((OUT / name).read_text())


def test_hashes():
    deps = read("freeze.json")
    for key, sha in deps.items():
        file = HERE / key if (HERE / key).exists() else next(HERE.parent.glob("v*/" + key))
        if key == "study26.py":
            original = HERE / "initial/study26.py"
            assert (
                original.read_bytes()
                .replace(
                    b"ROOT = HERE.parent\n",
                    b'ROOT = HERE.parent\nsys.path.insert(0, str(ROOT / "v18"))\n',
                )
                .replace(b"    times = {}", b"    frozen = None\n    times = {}")
                == file.read_bytes()
            )
            file = original
        b = file.read_bytes()
        if key == "events25.py" and hashlib.sha256(b).hexdigest() != sha:
            # A history-only API was appended after the primary single-frame code was frozen.
            b = b.split(b"def query_history(")[0].rstrip() + b"\n"
        assert hashlib.sha256(b).hexdigest() == sha, key
    assert read("allocation.json")["pool_sha"] == study.sha(OUT / "pool.npz")


def test_alignment_derivative():
    c = m.b.Joint()
    x = c.x[c.ca]
    rng = np.random.default_rng(715)
    a = rng.normal(0, 0.002, len(c.pairs))
    v = rng.normal(0, 1, len(a))
    target = x + rng.normal(0, 0.1, x.shape)
    f, g = m.objective(a, c, target, 0.0)
    delta = 1.0e-7
    diff = (
        m.objective(a + v * delta, c, target, 0.0)[0]
        - m.objective(a - v * delta, c, target, 0.0)[0]
    ) / (2 * delta)
    np.testing.assert_allclose(g @ v, diff, atol=2.0e-5, rtol=1.0e-6)
    _, R = m.fit_to(x, target)
    np.testing.assert_allclose(np.linalg.det(R), 1.0)


def test_fields_pool_and_event_scope():
    data = read("allocation.json")
    c = m.b.Joint()
    dev = m.event.load_refs("1gcyA02")[:2]
    assert hashlib.sha256(dev.tobytes()).hexdigest() == data["dev_sha"]
    model = m.event.fit("1gcyA02", dev, (m.model.v.PAIRS + 1).tolist())
    with np.load(OUT / "pool.npz") as z:
        paths, angles = z["paths"], z["angles"]
        np.testing.assert_allclose(m.fields(c.x[c.ca], dev), z["basis"], atol=1e-10)
    assert paths.shape == (12, 5, 797, 3)
    for a, xyz, row in zip(angles, paths, data["records"], strict=True):
        for t, y in zip(np.linspace(0, 1, 5), xyz, strict=True):
            np.testing.assert_allclose(y, c.map(t * a), atol=1e-10)
        assert row["ok"] == all(c.check(y)["ok"] for y in xyz)
        pred = m.event.predict_ca(model, xyz[-1, c.ca])
        assert not pred["supported"] and row["forecast"]["state"] == pred["state"]
        if pred["p_switch"] is not None:
            np.testing.assert_allclose(pred["p_switch"], row["forecast"]["p_switch"])


def test_design():
    data = read("allocation.json")
    expected = m.allocation([dict(r) for r in data["records"]])
    assert data["selected"] == expected["selected"]
    np.testing.assert_allclose(data["odds"], expected["odds"])
    assert len(set(tuple(x) for x in data["designs"])) == len(data["odds"])
    for ids in data["designs"]:
        assert set(np.array(ids) % 4) == set(range(4))
        assert list(np.bincount(np.array(ids) // 4)) == [2, 2, 2]
    for r in data["records"]:
        value = sum(
            p for p, ids in zip(data["odds"], data["designs"], strict=True) if r["id"] in ids
        )
        np.testing.assert_allclose(value, r["p"])
        assert value >= 0.125 - 1.0e-10


def test_pulse_and_rejection():
    logs = read("pulse.json")
    with np.load(OUT / "corrected.npz") as z:
        for k, r in enumerate(logs):
            _, di, u = pulse.draw(2600 + r["id"], np.array(r["profile"][0]))
            assert u == r["u"] and di == r["di"]
            vals = pulse.details(np.array(r["profile"]), 1, di, r["dH"], u)
            for name, value in vals.items():
                np.testing.assert_allclose(value, r[name])
            take = bool(vals["accepted"] and r["back_nm"] < 1e-4)
            assert take == r["kept"]
            np.testing.assert_array_equal(z["starts"][k], z["proposed" if take else "minimized"][k])


def test_end_to_end():
    direct = read("direct.json")
    deep = read("deep.json")
    assert deep["decision"] == direct["decision"] == study.sha(OUT / "allocation.json")
    for a, b in zip(deep["shots"], direct["shots"], strict=True):
        assert all(a[k] == b[k] for k in ["id", "phase", "velocity", "noise"])
    for arm in ["deep", "direct"]:
        rows, stats = study.evaluate(OUT, arm)
        for k, v in read("score-" + arm + ".json").items():
            np.testing.assert_allclose(stats[k], v)
        for r, s in zip(
            rows, csv.DictReader((OUT / f"score-{arm}.csv").read_text().splitlines()), strict=True
        ):
            for k, v in r.items():
                if k != "arm":
                    np.testing.assert_allclose(float(s[k]), v, atol=1.0e-9)
    costs = read("timing.json")
    assert costs["proposed_s"] == costs["generate"] + costs["deep"] + costs["score-deep"]
    assert costs["direct_s"] == costs["direct"] + costs["score-direct"]
