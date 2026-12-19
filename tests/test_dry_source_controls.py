"""Check no label access in metadata masks and no test outcomes in fold estimates."""

import json
import math
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def ctl(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_source_controls")


def test_mask_ignores_identity_outcome_and_values(ctl):
    row = dict.fromkeys(ctl.EXPOSURE_FIELDS, "")
    row.update(
        exposure_metadata_json='{"buffer":"a","calcium_added_mm":0}',
        readout_protocol_json='{"ph":7,"protocol":"text"}',
        observation_id="secret",
        source_id="s",
        value="1",
    )
    changed = dict(
        row,
        source_id="t",
        observation_id="other",
        value="90",
        exposure_metadata_json='{"buffer":"b","calcium_added_mm":1}',
        readout_protocol_json='{"ph":8,"protocol":"different","value":100}',
    )
    assert ctl._mask(row) == ctl._mask(changed)
    changed["exposure_metadata_json"] = '{"buffer":"b"}'
    assert ctl._mask(row) != ctl._mask(changed)


def test_leftmost_training_minimum_balances_studies(ctl):
    intervals = {1: (0, 0), 2: (10, 10), 3: (10, 10), 4: (10, 10)}
    studies = {1: "a", 2: "b", 3: "b", 4: "b"}
    assert ctl._center(list(intervals), intervals, studies) == 0
    assert ctl._center(list(intervals), intervals, studies, "midpoint") == 5
    assert ctl._center(list(intervals), intervals, studies, "upper") == 10
    assert ctl._center([1], {1: (3, math.inf)}, studies, "upper") == 3


def test_strict_train_only_and_unseen_fallback(ctl):
    groups = {1: "a", 2: "a", 3: "b", 4: "c"}
    studies = {k: k for k in groups}
    masks = {1: "A", 2: "MISSING", 3: "B", 4: "A"}
    labels = {1: (0, 0), 2: (3, 5), 3: (21, 24), 4: (59, 61)}
    plain, strat, support = ctl._controls(groups, studies, masks, labels)
    assert strat[2] == plain[2] == 24
    assert strat[1] == 59
    assert support == {"0": 2, "1": 2}
    labels[1], labels[2] = (41, 41), (99, 101)
    a, b, _ = ctl._controls(groups, studies, masks, labels)
    assert all(a[k] == plain[k] and b[k] == strat[k] for k in [1, 2])
    studies[1] = studies[3]
    with pytest.raises(ValueError, match="crosses"):
        ctl._controls(groups, studies, masks, labels)


def test_shared_shift_covers_pure_level_effect(ctl):
    studies = {1: "a", 2: "a", 3: "b"}
    preds = {ctl.CONDITION: {1: 3, 2: 5, 3: 0}, ctl.ESM: {1: 5, 2: 7, 3: 10}}
    intervals = {1: (4, 8), 2: (7, 7), 3: (10, 10)}
    loss = {k: ctl._losses(v, intervals) for k, v in preds.items()}
    result = ctl._shared_shift(list(studies), studies, studies, preds, loss)
    assert result["within_block_mae_change_bound_pp"] == 0
    assert result["common_shift_gain_range_pp"] == [5.75, 5.75]


def _blocks(ctl):
    rows = {
        k: dict(
            study_id="s",
            source_id="p",
            parent_id="f",
            denominator="d",
            readout_id="r",
            exposure_id=k % 2,
            series="t",
            construct_id=k // 2,
        )
        for k in range(4)
    }
    groups = {k: "g" for k in rows}
    intervals = {k: (k, k) for k in rows}
    methods = {ctl.CONDITION: dict.fromkeys(rows, 0), ctl.ESM: {k: k for k in rows}}
    return rows, groups, intervals, methods


def test_permutations_keep_entire_profiles_together(ctl):
    rows, groups, intervals, methods = _blocks(ctl)
    result = ctl._rank_blocks(rows, groups, intervals, methods)
    assert result["permutations"] == 2  # two trajectories, not four independent rows
    assert result["resolved"] == 2
    assert result["gain"] == 0.5
    assert result["two_sided_reference_tail"] == 1
    intervals[0] = (0, 2)
    assert ctl._rank_blocks(rows, groups, intervals, methods)["resolved"] == 1
    rows[1]["exposure_id"] = 3
    assert ctl._rank_blocks(rows, groups, intervals, methods)["status"] == "no_comparable_blocks"


def test_repeated_profile_cell_is_rejected(ctl):
    rows, groups, intervals, methods = _blocks(ctl)
    rows[1]["exposure_id"] = rows[0]["exposure_id"]
    with pytest.raises(ValueError, match="Repeated"):
        ctl._rank_blocks(rows, groups, intervals, methods)


def test_holm_is_monotone_includes_ties_and_caps_one(ctl):
    adjusted = ctl._holm(dict(a=0.01, b=0.011, c=0.011, d=0.8, e=0.9))
    assert adjusted == pytest.approx({"a": 0.05, "b": 0.05, "c": 0.05, "d": 1.0, "e": 1.0})
    with pytest.raises(ValueError, match="tail"):
        ctl._holm(dict(invalid=math.nan))


def test_separate_candidate_and_ties(ctl):
    rows, groups, intervals, methods = _blocks(ctl)
    methods["M2"] = dict.fromkeys(rows, 3)
    result = ctl._rank_blocks(rows, groups, intervals, methods, "M2")
    assert result["tied"] == 2
    assert result["half_credit"] == 0.5 and result["gain"] == 0
    assert result["two_sided_reference_tail"] == 1
    assert "esm35_half_credit" not in result
    assert ctl._rank_blocks(rows, groups, intervals, methods)["esm35_half_credit"] == 1


def test_unmatched_fold_rejected(ctl):
    row = dict(
        protocol="joint_strict",
        task_id=ctl.history.TASK,
        cohort="matched_ephod",
        model="M2",
        observation_id="sample",
        fold_id="wrong",
    )
    with pytest.raises(ValueError, match="mismatched"):
        ctl.review._collect(
            [row], {"sample": {"fold_id": "correct"}}, "matched_ephod", {"M2": "M2"}, {}
        )


def test_archived_totals_when_available(ctl):
    outputs = ROOT / "outputs"
    if not (outputs / "alkali-mac-training/optimization-v2/rounds/report.json").exists():
        pytest.skip("Historical archive unavailable")
    result = ctl.run_audit(outputs)
    assert result["support"]["matching_training_groups_by_row"] == {"0": 12, "1": 50}
    assert result["support"]["cross_group_triplet_and_mask_rows"] == 0
    assert result["controls"]["constant"] == result["controls"]["unseen_source_only"]
    assert result["controls"]["missingness_only"]["study_macro_pp"] == pytest.approx(23.31368197)
    assert result["rank_blocks"]["permutations"] == 276480
    assert result["rank_blocks"]["two_sided_reference_tail"] == pytest.approx(0.47361111)
    assert result["shared_shift"]["study"]["within_block_mae_change_bound_pp"] == pytest.approx(
        0.17720739
    )
    extra = result["extra_rank_blocks"]
    assert extra["post_hoc"] and extra["resolved"] == 50
    assert extra["before_profile_matching"]["resolved"] == 51
    assert extra["before_profile_matching"]["models"]["M2"]["correct"] == 44
    assert extra["permutations"] == result["rank_blocks"]["permutations"]
    assert [extra["models"][m]["correct"] for m in ctl.FIVE] == [43, 34, 19, 37, 22]
    assert extra["models"]["M2"]["two_sided_reference_tail"] == pytest.approx(3560 / 276480)
    assert extra["models"]["M2"]["holm_5"] == pytest.approx(0.064380787)
    assert extra["models"]["M2"]["holm_10"] == pytest.approx(0.128761574)
    assert (
        extra["models"]["M3_35M"]["two_sided_reference_tail"]
        == result["rank_blocks"]["two_sided_reference_tail"]
    )
    serialized = json.dumps(result, allow_nan=False)
    assert str(ROOT) not in serialized and "observation_id" not in serialized
