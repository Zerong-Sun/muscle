"""Aggregate-only checks of certificate, archive matching and numerical duplicates."""

import json
import math
from fractions import Fraction
from importlib import import_module
from pathlib import Path

import pytest

OUTPUTS = Path(__file__).resolve().parents[1] / "outputs"


@pytest.fixture
def limits(monkeypatch):
    monkeypatch.syspath_prepend(str(OUTPUTS.parent / "datasets/alkaliprotein"))
    return import_module("dry_limits")


def test_vectors_counted_on_all_rows(limits):
    t = limits.TOL
    x = (0, 1)
    assert limits._counts([x, x, (0, 1 + t), (t, 1 + t), (0, 10)]) == (4, 2)
    for case in ([(0,), (t,), (2 * t,)], [(0,), (2 * t,), (t,)]):
        with pytest.raises(ValueError, match="Non-transitive"):
            limits._counts(case)


def test_exact_certificate_and_censored_edges(limits):
    assert limits._fixed([(0,), (3,)], [(1, 1)], [Fraction(1)]) == 0
    weights = [Fraction(1, 3), Fraction(2, 3)]
    # Segment between (0, 0) and (3, 3). A common value of 2 is optimal.
    columns = [(0, 0), (3, 3)]
    targets = [(0, 1), (2, math.inf)]
    assert limits._fixed(columns, targets, weights) == Fraction(1, 3)
    assert limits._fixed(columns[::-1], targets, weights) == Fraction(1, 3)
    assert limits._fixed(columns + [(0, 2)], targets, weights) == 0


def test_no_false_claim_from_exhausting_edges(limits):
    # The origin lies strictly inside the triangle. Its edges are all suboptimal.
    with pytest.raises(ValueError, match="supporting plane"):
        limits._fixed([(1, 0), (0, 1), (-1, -1)], [(0, 0)] * 2, [Fraction(1, 2)] * 2)


def test_mixture_and_per_row_oracles_differ(limits):
    intervals = [(0, 0), (4, 4)]
    weights = [Fraction(1, 2)] * 2
    table = {"a": (0, 0), "b": (4, 4)}
    summary = limits._bounds(table, intervals, weights, dict.fromkeys(table.values(), (2, 2, 2)))
    assert summary["global_convex_min_pp"] == 2
    assert summary["per_observation_convex_floor_pp"] == 0


def test_transfer_uses_exact_fold_and_labels(limits):
    label = dict(
        domain="enzyme",
        unit="percent",
        study_id="s",
        construct_id="c",
        family_id="f",
        label_kind="interval",
        lower=1,
        upper=3,
        group_id="g",
        fold_id="f1",
        task_id=limits.views.ENZYME,
    )
    row = dict(
        label,
        lower="1",
        upper="3",
        cohort="matched",
        protocol=limits.views.STRICT,
        observation_id="key",
        prediction="1.25",
    )
    rows = [dict(row, model=m) for m in (*limits.TRANSFER, limits.SELECTION)]
    labels = {"key": label}
    assert limits._transfer(rows, labels)["constant"]["key"] == Fraction(5, 4)
    for invalid in (
        rows[1:],
        rows + rows[:1],
        [dict(rows[0], group_id="bad"), *rows[1:]],
        [dict(rows[0], fold_id="wrong"), *rows[1:]],
        [dict(rows[0], upper="4"), *rows[1:]],
        [dict(rows[0], prediction="nan"), *rows[1:]],
    ):
        with pytest.raises(ValueError):
            limits._transfer(invalid, labels)


@pytest.mark.skipif(
    not (OUTPUTS / "alkaliprotein/dry-diagnostics-2026-12-13").exists(),
    reason="No local archived comparisons",
)
def test_cumulative_limits(limits):
    result = limits.run_audit(OUTPUTS)
    assert result["predictions_checked"] == 34 * 62
    assert result["diagnostic_only"] and result["uses_heldout_labels"]
    stages = result["stages"]
    assert [r["nominal_columns"] for r in stages.values()] == [10, 23, 33, 34]
    assert [r["exact_unique_columns"] for r in stages.values()] == [9, 22, 29, 30]
    assert [r["distinct_columns"] for r in stages.values()] == [9, 20, 25, 26]
    assert [r["best_monotone_min_pp"] for r in stages.values()] == pytest.approx(
        [20.1094642857, 19.1448979592, 19.0502551020, 19.0502551020]
    )
    for stage in stages.values():
        assert stage["best_monotone_min_pp"] == stage["monotone_min_rounded_9dp_pp"]
    final = stages["with_nested_selection"]
    assert final["best_frozen_mae_pp"] == pytest.approx(28.20038756)
    assert final["global_convex_min_pp"] == pytest.approx(27.25089422)
    assert final["per_observation_convex_floor_pp"] == pytest.approx(15.93209952)
    text = json.dumps(result, allow_nan=False)
    assert all(k not in text for k in ("observation_id", "construct_id", "coefficients", "weights"))
