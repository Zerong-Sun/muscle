import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
sys.path.insert(0, str(HERE))
import split27 as s  # noqa: E402


def test_theory():
    # Position/velocity coordinates scaled to unit oscillator frequency.
    a = s.A
    assert abs(a * a - 3 * a + 1) < 1.0e-14

    def defect(e, k):
        def kick(c):
            return np.array([[1.0, 0.0], [-c * e, 1.0]])

        d = np.array([[1.0, e], [0.0, 1.0]])
        g = kick(k) @ d @ kick(2 - 2 * k) @ d @ kick(k)
        np.testing.assert_allclose(np.linalg.det(g), 1.0, atol=1.0e-14)
        return np.linalg.norm(g.T @ g - np.eye(2))

    assert defect(0.1, a) < 0.01 * defect(0.1, 0.5)
    assert 30 < defect(0.1, a) / defect(0.05, a) < 34


def test_inputs():
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        sha, path = line.split("  ")
        assert sha == hashlib.sha256((HERE / path).read_bytes()).hexdigest()
    assert len(list(s.inputs())) == 14
    assert json.loads((OUT / "timing.json").read_text())["openmm"] == "8.6.1"


def test_accounting():
    rows = list(csv.DictReader((OUT / "paths.csv").read_text().splitlines()))
    assert len(rows) == 28
    with np.load(OUT / "moves.npz") as z:
        ds, ends, ca = z["profiles"], z["ends"], z["ca"]
    for n, (grp, i, start, seed, di, u) in enumerate(s.inputs()):
        pair = rows[2 * n : 2 * n + 2]
        assert sorted(int(r["alt"]) for r in pair) == [0, 1]
        for label in ("e0", "k0", "source", "seed", "di", "u"):
            assert pair[0][label] == pair[1][label]
        for j, r in enumerate(pair):
            d = ds[2 * n + j]
            assert (r["group"], int(r["id"]), int(r["seed"]), int(r["di"]), float(r["u"])) == (
                grp,
                i,
                seed,
                di,
                u,
            )
            np.testing.assert_allclose(d[0], s.p.distances(start, ca), atol=1.0e-5, rtol=0)
            np.testing.assert_allclose(d[-1], s.p.distances(ends[2 * n + j], ca), atol=1.0e-10)
            dh = (float(r["e1"]) - float(r["e0"])) + (float(r["k1"]) - float(r["k0"]))
            w = s.p.work(d, s.p.schedule(1, di))
            np.testing.assert_allclose(
                [dh, w, dh - w], [float(r[k]) for k in ("dh", "work", "error")], atol=1.0e-9
            )
            for k, v in s.p.details(d, 1, di, dh, u).items():
                np.testing.assert_allclose(v, float(r[k]), atol=1.0e-9)
            assert float(r["inverse_nm"]) < 1.0e-4


def test_pair_counts():
    rows = list(csv.DictReader((OUT / "paths.csv").read_text().splitlines()))
    for key, n in [("minimized", 6), ("md", 8)]:
        sets = [
            sorted(
                (r for r in rows if r["group"] == key and int(r["alt"]) == j),
                key=lambda r: int(r["id"]),
            )
            for j in [0, 1]
        ]
        assert len(sets[0]) == n
        assert all(
            abs(float(b["error"])) < abs(float(a["error"])) for a, b in zip(*sets, strict=True)
        )
