"""Read-only paired diagnostics, including malformed synthetic records."""

import json
import math
from importlib import import_module
from pathlib import Path

import pytest

OUTPUTS = Path(__file__).resolve().parents[1] / "outputs"
ARCHIVE = OUTPUTS / "alkaliprotein/dry-diagnostics-2026-12-13"


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(OUTPUTS.parent / "datasets/alkaliprotein"))
    return import_module("dry_replay")


def test_anchored_prior_and_comparison(replay, tmp_path):
    (tmp_path / "SHA256SUMS").write_text("replaced")
    with pytest.raises(ValueError, match="manifest"):
        replay._previous(tmp_path)
    replay._compare({"summary": [1.00000000001]}, {"summary": [1.0]})
    for case in ({"summary": [1.01]}, {"other": [1]}, {"summary": [1, 2]}):
        with pytest.raises(ValueError, match="Historical"):
            replay._compare(case, {"summary": [1.0]})


def test_matching_checks_prediction_not_only_loss(replay):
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
        task_id=replay.views.ENZYME,
    )
    row = dict(
        label,
        lower="1",
        upper="3",
        cohort="matched_ephod",
        protocol=replay.views.STRICT,
        observation_id="key",
        prediction="2",
    )
    rows = [dict(row, model=name) for name in replay.MODELS]
    controls = {name: {"key": 2} for name in replay.CONTROLS.values()}
    labels = {"key": label}
    assert len(replay._matched(rows, labels, controls)) == 13
    for bad in (
        rows[1:],
        rows + rows[:1],
        rows + [dict(rows[0], model="unknown")],
        [dict(rows[0], fold_id="wrong"), *rows[1:]],
        [dict(rows[0], upper="4"), *rows[1:]],
        [dict(rows[0], prediction="inf"), *rows[1:]],
        [dict(r, prediction="1.5") if r["model"] == "M1" else r for r in rows],
    ):
        with pytest.raises(ValueError):
            replay._matched(bad, labels, controls)


def test_pairing_distinguishes_touching_intervals_and_checks_identity(replay):
    base = dict(
        study_id="s",
        readout_id="r",
        exposure_id="e",
        denominator="d",
        label_kind="interval",
        lower="2",
        upper="3",
    )
    obs = {
        0: dict(base, construct_id="a"),
        1: dict(base, construct_id="b", lower="3", upper="4"),
        2: dict(base, construct_id="c", lower="4", upper="5"),
        3: dict(base, construct_id="d", readout_id="other"),
        4: dict(base, construct_id="a", exposure_id="other", lower="5", upper="8"),
    }
    metadata = {i: {"exact_chain_group": o["construct_id"]} for i, o in obs.items()}
    groups = dict.fromkeys(obs, "g")
    assert replay._pairs(obs, metadata, groups, "exposure_id") == (3, [(2, 0, 1, 3)])
    assert replay._pairs(obs, metadata, groups, "construct_id") == (1, [(4, 0, 2, 6)])
    for identities, assignments in (
        (metadata, groups | {2: "another"}),
        (metadata | {2: metadata[0]}, groups),
    ):
        with pytest.raises(ValueError, match="Incompatible"):
            replay._pairs(obs, identities, assignments, "exposure_id")


def test_direction_distinct_from_gap_size_and_group_average(replay):
    obs = dict.fromkeys(range(6), {"study_id": "s"})
    groups = {i: i // 4 for i in obs}
    pairs = [(0, 1, 1, 2), (2, 3, 1, 2), (4, 5, 1, 2)]
    out = replay._performance(obs, groups, pairs, [1, 0, -1, 0, 1e-10, 0])
    assert (out["correct"], out["opposite"], out["ties"]) == (1, 1, 1)
    assert out["signed_gap_in_observed_range"] == out["smaller_than_observed_minimum"] == 1
    out = replay._performance(obs, groups, pairs, [1, 0, 3, 0, -2, 0])
    assert out["study"]["equal_weight"] == pytest.approx(2 / 3)
    assert out["independent_group"]["equal_weight"] == 0.5


def test_shared_label_bounds_and_one_sided_censoring(replay):
    assert replay._bounds(1, 5, (3, 3)) == [0, 0]
    assert replay._bounds(1, 5, (2, math.inf)) == [-2, 4]
    assert replay._bounds(5, 1, (2, math.inf)) == [-4, 2]
    assert replay._bounds(1, 5, (20, math.inf)) == [4, 4]
    assert replay._bounds(2, 2, (-math.inf, math.inf)) == [0, 0]


@pytest.mark.skipif(not ARCHIVE.exists(), reason="No local dry diagnostics")
def test_local_replay(replay):
    before = {p: p.stat().st_mtime_ns for p in ARCHIVE.iterdir() if p.is_file()}
    result = replay.run_audit(OUTPUTS)
    assert before == {p: p.stat().st_mtime_ns for p in before}
    assert result["previous_verified"]
    assert result["coverage"] == {"rows": 62, "models": 13, "independent_groups": 5}
    assert result["synthetic_ch1"]["correctness_patterns"]["000"] == 4
    assert result["synthetic_ch1"]["comparisons"] == 18
    bounds = result["common_truth_absolute_error_difference_pp"]
    assert bounds["study"][1] < 0 < bounds["independent_group"][1]
    first = result["enzyme_same_exposure"]
    assert (first["all_pairs"], first["distinct_direction"], first["excluded_overlap"]) == (
        58,
        51,
        7,
    )
    assert all(m["signed_gap_in_observed_range"] == 0 for m in first["models"].values())
    assert first["models"]["M2"]["correct"] == 44
    assert first["models"]["M6"]["opposite"] == 28
    second = result["enzyme_same_construct"]
    assert (second["all_pairs"], second["distinct_direction"], second["excluded_overlap"]) == (
        66,
        41,
        25,
    )
    assert second["by_series"]["same"]["independent_groups"] == 1
    assert second["by_series"]["same"]["models"]["M6"]["correct"] == 14
    assert second["by_series"]["different"]["models"]["M6"]["signed_gap_in_observed_range"] == 0
    text = json.dumps(result, allow_nan=False)
    assert "observation_id" not in text and "construct_id" not in text
