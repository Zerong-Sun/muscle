"""Independent checks of the four V35 slots, without OpenMM."""

import importlib
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"


@contextmanager
def isolated():
    previous = sys.path
    keys = ("physical35", "review35", "analyze31", "score31", "run31")
    saved = {k: sys.modules.pop(k) for k in keys if k in sys.modules}
    sys.path = [str(HERE), *previous]
    try:
        yield importlib.import_module("review35")
    finally:
        sys.path = previous
        for k in keys:
            sys.modules.pop(k, None)
        sys.modules.update(saved)


def test_verified_slots_and_scores():
    with isolated() as m:
        data = m.replay(OUT)
        saved = m.r.read(OUT / "assessment.json")
        m.analyze31.same(data, saved["assessment"])
        assert data["counts"] == dict(local=1, strict=0, direct_local=0, direct_strict=0)
        np.testing.assert_allclose(
            saved["total_s"], saved["score_s"] + data["physical_s"] + data["generation_s"]
        )
        with np.load(OUT / "deep.npz") as z, np.load(OUT / "minimized.npz") as v:
            assert z["ids"].tolist() == [4, 5, 6, 7]
            assert (z["target"] == -1).all() and z["paths"].shape == (8, 6, 51, 3)
            initial = np.repeat(v["starts"][:, v["ca"]], 2, axis=0)
            np.testing.assert_allclose(z["paths"][:, 0], initial, atol=1e-5, rtol=0)
            np.testing.assert_array_equal(z["paths"][:, -1], z["ends"][:, v["ca"]])
            x = z["paths"]
            closed = (
                np.linalg.norm(x[:, :, [25, 26, 28], :] - x[:, :, 32:33, :], axis=-1) < 0.77
            ).all(-1)
            assert closed[:, 0].all()
            assert closed[:, -3:].reshape(4, 6).all(1).tolist() == [False, True, False, False]
        assert [min(y["projection"]) >= 0.5 for y in data["rows"]] == [True, False, True, True]
        previous = m.r.read(m.PREV / "direct.json")["shots"]
        replay = m.r.read(OUT / "deep.json")["shots"]
        for actual, ref in zip(replay, previous[8:], strict=True):
            assert all(actual[k] == ref[k] for k in ("id", "phase", "velocity", "noise"))
