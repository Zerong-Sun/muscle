import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit23 as audit  # noqa: E402
import pulse23 as p  # noqa: E402

OUT = HERE / "results"


def records(name):
    return list(csv.DictReader((OUT / name).read_text().splitlines()))


def test_protocol():
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        sha, filename = line.split("  ")
        assert sha == hashlib.sha256((HERE / filename).read_bytes()).hexdigest()
    assert (
        hashlib.sha256(p.DATA.read_bytes()).hexdigest()
        == json.loads((OUT / "timing.json").read_text())["source_sha256"]
    )
    for arm in range(3):
        np.testing.assert_array_equal(p.schedule(arm, 0), p.schedule(arm, 1)[::-1])
    for d in p.CENTERS:
        assert p.direction(d).min() >= 0.05
        np.testing.assert_allclose(p.direction(d).sum(), 1.0)


def test_profiles_and_decisions():
    rows = records("paths.csv")
    assert {(int(r["frame"]), int(r["arm"])) for r in rows} == set(np.ndindex(32, 3)) and len(
        rows
    ) == 96
    with np.load(OUT / "states.npz") as f:
        ca, starts, ends, ds = [f[k] for k in ("ca", "starts", "ends", "profiles")]
    with np.load(p.DATA) as f:
        np.testing.assert_allclose(starts, f["inputs"][:32], rtol=0, atol=1e-5)
    for r, x, d in zip(rows, ends, ds, strict=True):
        t, arm = int(r["frame"]), int(r["arm"])
        np.testing.assert_allclose(d[0], p.distances(starts[t], ca), atol=1e-12)
        np.testing.assert_allclose(d[-1], p.distances(x, ca), atol=1e-12)
        seed, di, u = p.draw(t, d[0])
        assert (int(r["seed"]), int(r["direction"]), float(r["u"])) == (seed, di, u)
        e0, e1, k0, k1 = [float(r[k]) for k in ("e0", "e1", "k0", "k1")]
        dh = (e1 - e0) + (k1 - k0)
        w = p.work(d, p.schedule(arm, di))
        np.testing.assert_allclose(
            [dh, w, dh - w],
            [float(r[k]) for k in ("delta_H", "switch_work", "integration_error")],
            atol=1e-8,
        )
        # The total work telescopes across instantaneous changes of restraint.
        controls = np.vstack([np.zeros(4), p.schedule(arm, di), np.zeros(4)])
        switch = sum(
            p.potential(xi, h) - p.potential(xi, g)
            for xi, h, g in zip(d, controls[1:], controls[:-1], strict=True)
        )
        np.testing.assert_allclose(switch, w, atol=1e-10)
        val = p.details(d, arm, di, dh, u)
        for key, v in val.items():
            np.testing.assert_allclose(float(r[key]), v, atol=1e-10)
        reverse = p.details(d[::-1], arm, 1 - di, -dh, u)
        np.testing.assert_allclose(
            np.log(val["forward"]) + val["log_alpha"],
            -dh / p.RT + np.log(reverse["forward"]) + reverse["log_alpha"],
            atol=1e-10,
        )


def test_identical_inputs():
    rows = records("paths.csv")
    for t in range(32):
        paired = [r for r in rows if int(r["frame"]) == t]
        for key in ("e0", "k0", "seed", "u", "direction", "source"):
            assert len({r[key] for r in paired}) == 1


def test_external_readout():
    for data, filename in zip(audit.table(OUT), ["labels.csv", "summary.csv"], strict=True):
        for saved, computed in zip(records(filename), data, strict=True):
            for k, v in computed.items():
                np.testing.assert_allclose(v, float(saved[k]), atol=1e-10)
