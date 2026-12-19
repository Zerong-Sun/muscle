"""Fixed-panel review checks using toy numeric arrays and optional local archives."""

import json
from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_mechanism_review")


def test_all_nine_outcome_transitions(review):
    states = [-1, 0, 1]
    before = np.repeat(states, 3)
    after = np.tile(states, 3)
    matrix = review._transition(before, after)
    assert matrix.pop("delta_half_credit") == 0
    assert len(matrix) == 9 and set(matrix.values()) == {1}
    matrix = review._transition(np.array([-1, -1, 1, 0]), np.array([1, 0, -1, 1]))
    assert matrix["delta_half_credit"] == 0.25
    with pytest.raises(ValueError, match="transition"):
        review._transition(np.array([2]), np.array([0]))


def test_gap_curve_includes_both_ends_and_removes_whole_tie_groups(review):
    curve = review._gap_curve(
        np.array([5, 2, 2, 3]), {"test": np.array([-1, 0, 1, 1]), "absent": None}
    )
    assert [v["exclude_through_pp"] for v in curve] == [0, 2, 3, 5]
    assert [v["retained_pairs"] for v in curve] == [4, 2, 1, 0]
    assert [v["half_credit"]["test"] for v in curve] == [0.625, 0.5, 0.0, None]
    assert all(v["half_credit"]["absent"] is None for v in curve)


def test_matches_are_within_unequal_readouts_and_same_count_need_not_match_all(review):
    x = np.array([[1, 2, 3, 4], [2, 2, 3, 4], [3, 2, 3, 4], [4, 2, 3, 4]], float)
    y = np.array([9, 7, 7, 2])
    c = np.array([[1, 2, 1], [1, 1, 2], [2, 4, 2], [1, 2, 1]])
    panel = review._panel(x, y, c, c[:, 0], x.max(axis=1))
    assert panel["pairs"] == 5 and panel["measured_ties"] == 1
    assert panel["matching"]["same_count"]["pairs"] == 3
    assert panel["matching"]["same_composition"]["pairs"] == 1
    assert panel["matching"]["same_fractions"]["pairs"] == 3
    assert panel["module_spearman"]["M1_M2"] is None
    assert panel["equal_ablation"]["M1"]["same_other_three"]["correct"] == 5
    assert panel["equal_ablation"]["M1"]["delta_half_credit"] == -0.5
    assert panel["equal_ablation"]["M1"]["loo_delta_range"] == [-0.5, -0.5]
    equal = panel["methods"]["equal"]
    assert equal["loo"]["half_credit_range"] == [1.0, 1.0]
    assert equal["vs"]["max"]["tied_to_correct"] == 5
    assert equal["vs"]["simple_count"]["tied_to_correct"] == 3


def test_missing_module_blocks_combinations_and_no_implicit_reweighting(review):
    x = np.array([[1, 3, 2, 3], [2, np.nan, 1, 3], [4, 3, 4, 3]], float)
    y = np.array([1, 2, 4])
    c = np.array([[1, 2], [2, 1], [3, 0]])
    panel = review._panel(x, y, c, c[:, 0], np.nanmax(x, axis=1))
    assert panel["covered"]["M2"] == 2
    assert panel["matching"]["length_retention_rho"] is None
    assert panel["methods"]["max"]["loo"]["rho_range"] == pytest.approx([1, 1])
    assert panel["methods"]["max"]["loo"]["defined_rho"] == 2
    assert panel["methods"]["M4"]["loo"]["rho_range"] is None
    assert panel["methods"]["M1"]["loo"]["deletions"] == 3
    for key in ("M2", "without_M2", "equal", "percentile"):
        assert panel["methods"][key] is None
        assert all(r["half_credit"][key] is None for r in panel["gap_curve"])
    assert not any(panel["equal_ablation"].values())
    with pytest.raises(ValueError, match="coverage"):
        review._panel(x, y, c, c[:, 0], np.zeros(3))


def test_only_pinned_release(review, tmp_path):
    folder = tmp_path / "alkaliprotein" / "release-v0.6.2"
    folder.mkdir(parents=True)
    (folder / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="Different release"):
        review.run_audit(tmp_path)


def test_public_snapshot_if_installed(review, monkeypatch):
    if not (ROOT / "outputs/alkaliprotein/release-v0.6.2/manifest.json").is_file():
        pytest.skip("Public snapshot unavailable")
    monkeypatch.setattr(review.archive, "_grid_diagnostic", lambda *args: pytest.fail("No fitting"))
    report = review.run_audit(ROOT / "outputs")
    json.dumps(report, allow_nan=False)
    scenes = report["scenarios"]
    for panel in scenes["as_recorded"]["panels"].values():
        assert panel["methods"]["equal"] is None
        assert panel["covered"]["M2"] == panel["covered"]["M4"] == 0
    first, second = scenes["nominal_ph_sensitivity"]["panels"].values()
    for p in (first, second):
        assert p["matching"]["same_composition"]["pairs"] == 0
        assert p["matching"]["same_fractions"]["pairs"] == 0
        assert p["gap_curve"][0]["retained_pairs"] == p["pairs"]
        assert p["gap_curve"][-1]["retained_pairs"] == 0
        for name, stats in p["methods"].items():
            assert p["gap_curve"][0]["half_credit"][name] == stats["half_credit"]
            assert stats["loo"]["deletions"] == p["rows"]
            for baseline, transitions in stats["vs"].items():
                expected = stats["half_credit"] - p["methods"][baseline]["half_credit"]
                assert transitions["delta_half_credit"] == pytest.approx(expected)
                assert sum(n for k, n in transitions.items() if "_to_" in k) == p["pairs"]
    assert [p["matching"]["same_length_and_count"]["pairs"] for p in (first, second)] == [25, 176]
    assert [len(p["gap_curve"]) for p in (first, second)] == [48, 34]
    assert first["methods"]["equal"]["vs"]["simple_count"]["correct_to_wrong"] == 53
    assert second["methods"]["equal"]["vs"]["simple_count"]["wrong_to_correct"] == 118
