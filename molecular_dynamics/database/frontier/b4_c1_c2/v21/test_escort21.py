"""Offline audit of the stored work, rejection records, paired draws and reversals."""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import escort21 as s  # noqa: E402

OUT = HERE / "results"


def rows(name):
    return list(csv.DictReader((OUT / f"{name}.csv").read_text().splitlines()))


def test_frozen():
    for root in [HERE, HERE / "initial"]:
        for line in (root / "protocol.sha256").read_text().splitlines():
            digest, filename = line.split("  ")
            assert hashlib.sha256((root / filename).read_bytes()).hexdigest() == digest
    assert "NaN" in (HERE / "initial/failure.txt").read_text()


def test_local_metropolis_and_work():
    ledger = rows("segments")
    paths = rows("paths")
    assert len(paths) == 32 and len(ledger) == 32 * 24
    assert len({r["seed"] for r in ledger}) == 768
    for t, p in enumerate(paths):
        seg = ledger[24 * t : 24 * (t + 1)]
        work = 0.0
        for j, r in enumerate(seg):
            assert (int(r["frame"]), int(r["step"])) == (t, j)
            assert int(r["seed"]) == s.velocity_seed(t, j)
            a = {k: float(v) for k, v in r.items()}
            if j:
                assert a["previous"] == float(seg[j - 1]["after"])
            dh = (a["p1"] - a["p0"]) + (a["k1"] - a["k0"])
            assert dh == a["delta_h"]
            take = np.log(a["u"]) < -dh / s.m.prev.RT
            assert int(take) == a["accept"]
            local = (a["p0"] - a["previous"]) + (a["after"] - (a["p1"] if take else a["p0"]))
            assert a["work"] == local
            work += local
        assert float(p["work"]) == work
        assert float(p["delta_U"]) == float(seg[-1]["after"]) - float(seg[0]["previous"])
    assert sum(int(r["accept"]) for r in ledger) == 572


def test_paired_replay():
    ca, xs, anchors, theta, axes, bonds, depth, _ = s.m.source()
    with np.load(OUT / "states.npz") as data:
        start, end, choices = data["starts"], data["ends"], data["choices"]
    np.testing.assert_allclose(start, xs[:32], atol=1e-5, rtol=0)
    ledger = rows("segments")
    for t, p in enumerate(rows("paths")):
        x = start[t]
        k, d, q, u, rng = s.choose(x, ca, anchors, t)
        assert (int(p["channel"]), int(p["sign"]), float(p["u"])) == (k, 1 - 2 * d, u)
        np.testing.assert_allclose(float(p["forward"]), q, atol=1e-12)
        np.testing.assert_array_equal(
            rng.random(24), [float(r["u"]) for r in ledger[t * 24 : (t + 1) * 24]]
        )
        assert s.m.prev.state(x, ca) == int(p["source"])
        whole = s.m.turn(x, axes, depth, (1 - 2 * d) * theta[k])
        for prefix, y in [("whole_", whole), ("", end[t])]:
            r = s.m.prev.proposal(y, ca, anchors)[k, 1 - d]
            assert s.m.prev.state(y, ca) == int(p[prefix + "target"])
            np.testing.assert_allclose(float(p[prefix + "reverse"]), r, atol=1e-12)
            a = min(0.0, -float(p[prefix + "work"]) / s.m.prev.RT + np.log(r / q))
            np.testing.assert_allclose(a, float(p[prefix + "log_accept"]), rtol=1e-13)
            assert int(np.log(u) < a) == int(p[prefix + "accept"])
        np.testing.assert_array_equal(choices[t], end[t] if int(p["accept"]) else x)


def test_diagnostics():
    diag = rows("reversal")
    assert len(diag) == 32 and max(float(i["max_nm"]) for i in diag) < 1e-5
    table = rows("paths")
    assert sum(float(r["work"]) < float(r["whole_work"]) for r in table) == 28
    for p in ["", "whole_"]:
        assert sum(int(r[p + "target"]) * int(r["source"]) == -1 for r in table) == 2
        assert not any(int(r[p + "accept"]) for r in table)
