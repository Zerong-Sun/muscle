import numpy as np
import pytest

from molecular_dynamics.database.frontier.c5.v1.temperature.review import (
    analyze,
    distribution,
    interval,
)


def test_replica_permutation_and_unpaired_contrast():
    values = np.array([1, 2, 4, 8, 16])
    assert distribution(values)[1].sum() == 5**5
    lo, hi = interval(values, values)
    assert lo < 0 < hi
    np.testing.assert_array_equal([lo, hi], interval(values[::-1], values))
    np.testing.assert_array_equal(interval(np.full(5, 70), np.full(5, 80)), [-10, -10])
    with pytest.raises(ValueError):
        interval(values[:4])


def test_fixed_masks_full_windows_and_unpaired_baselines():
    tables = analyze()
    rows = tables["conditions.csv"]
    assert len(rows) == 50 and len(tables["replicas.csv"]) == 250
    for r in rows:
        assert r["frames"] == 400 and r["replicas"] == 5
        assert not r["paired_seeds"] and (r["delta_vs_320_pp"] is None) == (r["temp_K"] == 320)
        assert r["min_pct"] <= r["mean_pct"] <= r["max_pct"]
        assert (
            len(
                {
                    s["pairs"]
                    for s in rows
                    if s["system"] == r["system"] and s["scope"] == r["scope"]
                }
            )
            == 1
        )
