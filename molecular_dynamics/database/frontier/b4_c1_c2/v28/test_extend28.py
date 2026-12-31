import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
sys.path.insert(0, str(HERE))
import extend28 as trial  # noqa: E402
import score28 as report  # noqa: E402


def test_dependencies():
    files = [
        HERE / "PROTOCOL.md",
        HERE / "extend28.py",
        trial.BASE / "corrected.npz",
        trial.BASE / "pool.npz",
        trial.ROOT / "v18/physical18.py",
    ]
    assert json.loads((OUT / "freeze.json").read_text()) == {p.name: trial.sha(p) for p in files}


def test_shots():
    jobs = json.loads((OUT / "timing.json").read_text())["shots"]
    with np.load(OUT / "shots.npz") as f, np.load(trial.BASE / "corrected.npz") as z:
        assert np.isfinite(f["energy"]).all()
        assert f["paths"].shape == (12, 51, 56, 3)
        np.testing.assert_allclose(f["paths"][:, -1], f["ends"][:, f["ca"]], atol=1e-10)
        for i in trial.IDS:
            pair = [j for j in jobs if j["id"] == i]
            for rep in [1, 2]:
                group = [j for j in pair if j["rep"] == rep]
                assert len(group) == 2 and {j["arm"] for j in group} == {"direct", "joint"}
                assert all(
                    j["velocity"] == trial.seed(i, rep, 0) and j["noise"] == trial.seed(i, rep, 1)
                    for j in group
                )
        for k, j in enumerate(jobs):
            if j["id"] == 7 and j["arm"] == "joint":
                np.testing.assert_array_equal(
                    f["starts"][k], z["starts"][z["ids"].tolist().index(7)]
                )


def test_frozen_scores():
    for records, path in zip(report.evaluate(OUT), ["summary.csv", "frames.csv"], strict=True):
        other = list(csv.DictReader((OUT / path).read_text().splitlines()))
        for a, b in zip(records, other, strict=True):
            for key, v in a.items():
                if isinstance(v, str):
                    assert v == b[key]
                else:
                    np.testing.assert_allclose(v, float(b[key]), atol=1.0e-10)
    frames = list(csv.DictReader((OUT / "frames.csv").read_text().splitlines()))
    assert len(frames) == 612
    for f in frames:
        assert int(f["joint_frame"]) == int(int(f["state"]) == 1 and float(f["projection"]) >= 0.5)


def test_sensitivity_and_chart():
    import chart28
    import sensitivity28 as s

    actual = s.readout(OUT)
    expected = csv.DictReader((OUT / "sensitivity.csv").read_text().splitlines())
    assert len(actual) == 36
    for a, b in zip(actual, expected, strict=True):
        for k, v in a.items():
            if k == "arm":
                assert v == b[k]
            else:
                np.testing.assert_allclose(v, float(b[k]), atol=1e-10)
    assert (HERE / "retention.svg").read_text() == chart28.plot()
