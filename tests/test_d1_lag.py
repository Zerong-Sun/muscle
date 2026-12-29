"""No reference read, no transfer of labels across groups or branches."""

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v1.lag import response as lag


def test_keys_groups_and_clock(monkeypatch):
    with np.load(lag.ARCHIVE) as archive:
        container = type(archive)
    get = container.__getitem__

    def guarded(obj, key):
        assert key.endswith(("_plain_xyz", "_plain_b_xyz"))
        return get(obj, key)

    monkeypatch.setattr(container, "__getitem__", guarded)
    groups, data, log = lag.inputs()
    assert len(log) == 40 and len(data) == 40
    assert groups["1kwgA03"] == groups["1gcyA02"]
    for g in set(groups.values()):
        for test_seed in lag.SEEDS:
            train = lag.training(groups, data, g, test_seed)
            assert len(train) in (12, 16)
            assert all(groups[d] != g and seed != test_seed for d, seed, _ in train)
    for row in log:
        assert row["valid_structure"] and row["valid_time"]
        assert row["step_indices"] == [72, 104, 136, 168, 200]


@pytest.mark.parametrize(
    "field,value",
    [
        ("valid_time", False),
        ("frame_steps", [72, 104, 168, 136, 200]),
        ("save_interval_ps", 0.128),
        ("temperature_K", 300),
    ],
)
def test_forbid_invalid_segments(monkeypatch, field, value):
    original = lag.sources._coordinates

    def corrupted(*args, **kw):
        return {**original(*args, **kw), field: value}

    monkeypatch.setattr(lag.sources, "_coordinates", corrupted)
    with pytest.raises(ValueError, match="Ineligible"):
        lag.inputs()


def test_fit_and_prefix_only():
    x = np.arange(5)[:, None, None] * np.array([[[1.0, 2.0, 3.0]]])
    for horizon in (1, 2):
        assert lag.fit({("d", 1, 0): x}, {"d": "g"}, "ordered", horizon) == pytest.approx(horizon)
    a = np.random.default_rng(29).normal(size=(5, 20, 3))
    np.testing.assert_allclose(lag.align(a)[:3], lag.align(a[:3]))
    np.testing.assert_allclose(lag.predict(a[:3] + 5, 0.5), lag.predict(a[:3], 0.5), atol=1e-12)
    with pytest.raises(ValueError):
        lag.predict(a, 0.5)


def test_freeze_and_rescore(tmp_path, monkeypatch):
    lag.freeze(tmp_path)
    monkeypatch.setattr(lag, "fit", lambda *a: pytest.fail("evaluation retrained"))
    rows = lag.score(tmp_path)
    assert len(rows) == 100 and len(lag.summarize(rows)) == 6
    assert all(0 <= r["min_nm"] <= r["rmse_nm"] <= r["max_nm"] for r in rows)
    (tmp_path / "predictions.npz").write_bytes(b"invalid")
    with pytest.raises(ValueError, match="artifact"):
        lag.score(tmp_path)
