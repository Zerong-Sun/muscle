"""Consistency of review artifacts and independent numeric checks."""

import csv
import importlib
import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def review(monkeypatch):
    pytest.importorskip("duckdb")
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return importlib.import_module("build_dry_program")


@pytest.fixture
def material(review):
    if not (review.DEST / "verification.json").exists():
        pytest.skip("Archived dry study not installed")
    info = review.load(review.DEST / "verification.json")
    d = {}
    for name, sha in info["artifacts"].items():
        assert review.digest(review.DEST / name) == sha
        d[Path(name).stem] = review.load(review.DEST / name)
    return d


def test_all_directions(review):
    rows = review.stages()
    assert [row["stage"] for row in rows] == list(range(1, 9))
    assert {int(t) for r in rows for t in r["directions"].split(",")} == set(range(1, 11))


def test_article_integrity_and_exclusions(review, material):
    ref = importlib.import_module("dry_reference_check")
    with pytest.raises(ValueError, match="version changed"):
        ref.check_article(ref.PUBLIC[0][0], b"altered")
    case = material["reference_check"]
    assert len(case["sources"]) == 3
    assert not any(r["eligible"] for r in case["sources"])
    assert case["time_ratio_check"]["within_001pp"] == 20
    assert case["time_ratio_check"]["above_half_last_decimal"] == 2
    assert case["added_validation_rows"] == 0


def test_paired_and_comparable(review, material):
    review.validate(material, review.load(review.OLD))
    n = material["replay"]["enzyme_same_exposure"]
    assert n["distinct_direction"] == 51
    assert all(not r["signed_gap_in_observed_range"] for r in n["models"].values())
    assert n["models"]["M2"]["correct"] == 44
    review.check_registry(review.DEST / "evidence.sqlite", material["evidence_registry"])


def test_wrong_digest_must_fail(review, material):
    material["article_checks"].clear()
    with pytest.raises(ValueError, match="article receipt"):
        review.validate(material, review.load(review.OLD))


def test_wrong_control_must_fail(review, material):
    material["source_controls"]["controls"]["condition_baseline"]["study_macro_pp"] += 1
    with pytest.raises(ValueError, match="Control mismatch"):
        review.validate(material, review.load(review.OLD))


def test_numerical_crosscheck(review, material):
    data = material["benchmark"]["methods"]
    for row in data.values():
        assert row["pooled_interval_rmse"] >= row["pooled_interval_mae"]
        assert row["point_rmse"] >= row["point_mae"]
    assert min(data, key=lambda k: data[k]["study_interval_mae"]) == "rlattr"
    assert min(data, key=lambda k: data[k]["group_interval_mae"]) == "conditions_rbf"
    assert math.isclose(
        data["rlattr"]["study_interval_mae"],
        material["limits"]["stages"]["with_nested_selection"]["best_frozen_mae_pp"],
    )


def test_benchmark_roundtrip(review, material):
    rows = review.dry_benchmark.rows(material, review.load(review.OLD))
    with (review.DEST / "benchmark.csv").open() as f:
        assert len(list(csv.DictReader(f))) == len(rows)
    with review.duckdb.connect(str(review.DEST / "benchmark.duckdb"), read_only=True) as c:
        assert c.execute("select count(*) from benchmark").fetchone() == (len(rows),)
        assert c.execute(
            "select count(*) from benchmark where panel='format_only' and estimate is null"
        ).fetchone() == (2,)
        assert c.execute("select count(*) from sensitivity").fetchone() == (164,)
        assert c.execute("select count(*) from budget").fetchone() == (126,)
        assert {
            k: json.loads(v) for k, v in c.execute("select * from reports").fetchall()
        } == material


def test_tied_rank_denominator(review):
    mod = importlib.import_module("dry_mechanism_review")
    np = review.np
    v = np.array([1, 2, 2, 3], dtype=float)
    y = np.array([5, 4, 3, 3], dtype=float)
    x = np.column_stack((v, v, v, np.ones(4)))
    p = mod._panel(x, y, np.ones((4, 2)), v, x.max(axis=1))
    # Six pairs minus one score tie and one separate outcome tie.
    assert p["methods"]["M1"]["tau_b_retention_aligned"] == pytest.approx(4 / 5)
    assert p["methods"]["M4"]["tau_b_retention_aligned"] is None
