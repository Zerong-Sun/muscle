"""Checks of the synthetic 181 archival comparison and its missing-data behavior."""

import csv
import json
from importlib import import_module
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("Bio")


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    return import_module("ch1_stage2_review")


def context(r):
    parent = "A" * 240
    mask = np.zeros(240)
    mask[4:109] = 1
    return [
        np.zeros(240, dtype=int),
        np.ones(240),
        mask,
        np.full((8, 240, 21), -np.log(21)),
        parent,
    ]


def test_context_window(review):
    assert review.checked_context(*context(review)).shape == (8, 105, 21)


@pytest.mark.parametrize("field", ["sequence", "missing", "shift", "nan", "normalization", "count"])
def test_context_reject(review, field):
    args = context(review)
    if field == "sequence":
        args[0][12] = 3
    if field == "missing":
        args[1][-1] = 0
    if field == "shift":
        args[2] = np.roll(args[2], 1)
    if field == "nan":
        args[3][0, 15, 3] = np.nan
    if field == "normalization":
        args[3][0, 15, 3] = 0
    if field == "count":
        args[3] = args[3][:-1]
    with pytest.raises(ValueError):
        review.checked_context(*args)


def fixture_inputs(review):
    base = {}
    row = {}
    for name in review.SCENARIOS:
        base[name] = {}
        for key, score in zip(review.MODULES, [0.85, 0.52, 0.76, 0.91], strict=True):
            missing = name == "recorded_unknown_ph" and key in ("M2", "M4")
            base[name][key] = {
                "mean": None if missing else score,
                "coverage": 0 if missing else 0.2,
            }
            row[f"{name}_{key}_delta"] = "" if missing else "0"
            row[f"{name}_{key}_coverage"] = "0" if missing else "0.2"
    row["chemistry_pass"] = "False"
    return base, row


def test_max_is_not_mean(review):
    base, row = fixture_inputs(review)
    for n in review.SCENARIOS:
        row[f"{n}_M1_delta"] = "-0.08"
    row["chemistry_pass"] = "True"
    out = review.chemical(base, row)
    assert out["chem"] and not out["max_sensitivity"]
    assert out["max_delta"] == 0 and out["equal_mean_delta"] == pytest.approx(-0.02)


def test_restricted_max_sensitivity(review):
    base, row = fixture_inputs(review)
    for n in [review.NOM, review.ALT]:
        row[f"{n}_M4_delta"] = "-0.01"
        row[f"{n}_M4_coverage"] = str(47 / 240)
    out = review.chemical(base, row)
    assert not out["chem"] and out["max_sensitivity"]
    assert out["max_delta"] == pytest.approx(-0.01) and out["M4_change_n"] == -1
    row[f"{review.NOM}_M4_delta"] = "-0.05"
    with pytest.raises(ValueError, match="Scenario"):
        review.chemical(base, row)


def test_no_assigned_missing_score(review):
    base, row = fixture_inputs(review)
    row["recorded_unknown_ph_M2_delta"] = "0.0"
    with pytest.raises(ValueError, match="Unmatched"):
        review.chemical(base, row)


def test_full_archive_replay(review, monkeypatch, tmp_path):
    paths = list(review.OUT.glob("context_*/*/*.npz"))
    if not paths:
        pytest.skip("External reference archive absent")
    assert len(paths) == 4
    inputs = review.inputs()
    monkeypatch.setattr(review, "inputs", lambda: inputs)
    monkeypatch.setattr(review, "OUT", tmp_path)
    report = review.build()
    assert report["total"] == 1995
    assert report["groups"]["intersection"]["n"] == 10
    assert report["groups"]["intersection"]["max_better"] == 1
    assert report["chem_and_all_structures"]["n"] == 8
    assert report["chem_and_all_structures"]["max_better"] == 0
    assert len(report["chem_and_all_structures_negative_fold"]) == 7
    assert report["also_lower_max"] == []
    assert report["exploratory_max_rule"]["with_local_and_full"]["n"] == 4
    assert report["binding_ddg"] is report["rosetta_ddg"] is report["maskrgnn"] is None
    with (tmp_path / "reconciled.csv").open() as f:
        items = {x["change"]: x for x in csv.DictReader(f)}
    assert len(items) == 1995
    assert float(items["R7E"]["M4_delta"]) == pytest.approx(-0.00886627348)
    assert items["R7E"]["M4_change_n"] == "-1"
    assert all(not r["binding_ddg"] and not r["measured_post_DBC10"] for r in items.values())
    assert json.loads((tmp_path / "review.json").read_text()) == report


def test_prediction_alignment_and_support(review, monkeypatch, tmp_path):
    if not (review.OUT / "fab_quality.json").exists():
        pytest.skip("No external structural archive")
    tool = import_module("ch1_stage2_coordinates")
    for name in ("comparators.csv", "max_sensitivity.csv"):
        (tmp_path / name).write_bytes((review.OUT / name).read_bytes())
    monkeypatch.setattr(review, "OUT", tmp_path)
    monkeypatch.setattr(tool, "OUT", tmp_path)
    tool.audit_support()
    with (tmp_path / "support_decomposition.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 68
    assert all(
        float(r["common_contribution"]) + float(r["other_contribution"])
        == pytest.approx(float(r["total_delta"]))
        for r in rows
    )
    metrics = tool.complex_quality()
    assert metrics["binding_ddg"] is None and metrics["shared_contact_pairs"] == 0
    assert all(x["shared"] == 0 for x in metrics["contact_sensitivity"].values())
    assert [s["contact_pairs_5A"] for s in metrics["samples"]] == [3, 0]
    for sample in metrics["samples"]:
        pairs = sample["pair_iptm"]
        assert all(float(pairs["0"][k]) < 0.15 for k in ("1", "2"))
        assert pairs["1"]["2"] > 0.85


def test_folding_control_and_geometry(review):
    if not (review.OUT / "reciprocity.json").exists():
        pytest.skip("No external folding archive")
    control = json.loads((review.OUT / "reciprocity.json").read_text())
    assert set(control) == {"D6Q", "Q11L", "R7E"}
    for item in control.values():
        assert all(a * b < 0 for a in item["forward"] for b in item["reverse"])
        assert item["sum_all_pairs"] == pytest.approx(
            [a + b for a in item["forward"] for b in item["reverse"]]
        )
    with (review.OUT / "geometry_deltas.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 16
    for r in rows:
        assert float(r["M1_full_delta"]) == pytest.approx(
            float(r["M1_window_contribution"]) + float(r["M1_outside_contribution"])
        )
    always_down = {
        name
        for name in control
        if all(float(r["M1_full_delta"]) < 0 for r in rows if r["reference"] == name)
    }
    assert always_down == {"Q11L"}
