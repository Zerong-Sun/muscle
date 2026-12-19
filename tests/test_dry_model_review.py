"""Archive alignment tests without running or loading any predictor."""

import json
import sqlite3
from contextlib import closing
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_model_review")


def _prediction(review):
    label = dict(
        task_id=review.base.ENZYME,
        domain="enzyme",
        unit="percent",
        study_id="s",
        construct_id="c",
        family_id="f",
        label_kind="interval",
        group_id="g",
        fold_id="fold",
        lower=1,
        upper=4,
    )
    row = dict(
        label,
        protocol=review.base.STRICT,
        model="M1",
        cohort="matched_ephod",
        observation_id="obs",
        lower="1",
        upper="4",
        prediction="2",
    )
    return row, {"obs": label}


def test_compare_raw_controls_even_when_interval_errors_tie(review):
    row, labels = _prediction(review)
    predictions = {}
    aliases = {"M1": "conditions"}
    result = review._collect([row], labels, "matched_ephod", aliases, predictions)
    assert result == {"conditions": {"obs": 0}}
    with pytest.raises(ValueError, match="Unmatched"):
        review._collect([dict(row, prediction="3")], labels, "matched_ephod", aliases, predictions)


def test_require_identical_membership_and_labels(review):
    row, labels = _prediction(review)
    for rows, msg in [
        ([], "Incomplete"),
        ([row, row], "Duplicate"),
        ([dict(row, fold_id="other")], "mismatched"),
        ([dict(row, upper="5")], "label"),
        ([dict(row, domain="other")], "identity"),
    ]:
        with pytest.raises(ValueError, match=msg):
            review._collect(rows, labels, "matched_ephod", {"M1": "conditions"}, {})


def test_require_training_coverage(review):
    row, labels = _prediction(review)
    fold = dict(row, held_rows=1, train_rows=0, status="scored")
    review._folds([fold], labels, "matched_ephod")
    with pytest.raises(ValueError, match="coverage"):
        review._folds([dict(fold, train_rows=1)], labels, "matched_ephod")


def test_signed_and_weighted_metrics_have_distinct_meanings(review):
    metrics = review._metrics([(-2, 3), (1, 1)])
    assert metrics["mae_ph"] == 1.5
    assert metrics["weighted_mae_ph"] == 1.75
    assert metrics["mean_error_ph"] == -0.5
    assert metrics["rmse_ph"] == pytest.approx(2.5**0.5)


def test_readonly_local_search(review, tmp_path):
    path = tmp_path / "archive.sqlite"
    with closing(sqlite3.connect(path)) as db:
        for table in ("evidence_views", "constructs", "supplemental_reference_evidence"):
            db.execute(f"CREATE TABLE {table} (label TEXT)")
            db.executemany(
                f"INSERT INTO {table} VALUES (?)", [("Protein MPNN",), ("Mask-RGNN",), (None,)]
            )
        db.commit()
    before = review.base._hash(path)
    rows = review._local_search(path)
    assert rows["evidence_views"] == dict(rows=3, explicit_model_mentions=2)
    assert review.base._hash(path) == before


def test_summaries_not_endpoint_data_and_reject_tampering(review, tmp_path):
    checks = []
    for name, metric in review.CLAIMS.items():
        record = dict(
            schema="alkaliprotein.model_output_audit.v1",
            model=name,
            metric=metric,
            status="format_checked_only",
            roles={"sample": 1},
            records=1,
            chain_count_histogram={"1": 1},
            distinct_sequence_strings=1,
            alkali_retention=None,
            fasta_sha256="a" * 64,
            reference_source_sha256="b" * 64,
        )
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(record))
        checks.append(f"{review.base._hash(path)}  {path.name}")
    manifest = tmp_path / "SHA256SUMS.txt"
    manifest.write_text("\n".join(checks))
    assert not review._model_outputs(tmp_path)["ProteinMPNN"]["eligible_for_paired_test"]
    path.write_text(json.dumps(dict(record, alkali_retention=1)))
    with pytest.raises(ValueError, match="Checksum"):
        review._model_outputs(tmp_path)
    checks[-1] = f"{review.base._hash(path)}  {path.name}"
    manifest.write_text("\n".join(checks))
    with pytest.raises(ValueError, match="reassessment"):
        review._model_outputs(tmp_path)


def test_local_archives_when_available(review):
    outputs = ROOT / "outputs"
    if not (
        outputs / "alkali-mac-training/ephod/matched-baselines/development_predictions.csv"
    ).is_file():
        pytest.skip("Local archived endpoint files unavailable")
    report = review.run_audit(outputs)
    serialized = json.dumps(report, allow_nan=False)
    assert "sequence_sha256" not in serialized
    enzyme = report["enzyme"]
    assert enzyme["coverage"] == dict(rows=62, study_id=7, construct_id=23, group_id=5)
    assert enzyme["study_macro_mae_pp"]["rlattr"] == pytest.approx(28.20038756)
    assert enzyme["study_macro_mae_pp"]["esm1v_phopt"] == pytest.approx(44.96656933)
    assert enzyme["study_macro_mae_pp"]["conditions_phopt"] == pytest.approx(35.88591920)
    assert enzyme["paired"]["rlattr"]["group_delta_pp"] == pytest.approx(-0.87851343)
    vs35 = enzyme["paired"]["rlattr_vs_esm35m"]
    assert vs35["groups_improved"] == 2
    assert vs35["omit_one_group_delta_range_pp"] == pytest.approx([-1.1153758, 1.5838371])
    assert enzyme["auxiliary_training_contact"]["phopt"] == dict(exact=0, identity_ge_30pct=21)
    ph = report["phopt"]
    assert ph["distinct_test_sequences"] == 1945
    metrics = ph["test"]["round_two_selected"]
    for key, count, mae in [
        ("all", 1947, 0.63015325),
        ("ph_at_least_9", 125, 1.35531597),
        ("ph_at_least_10", 22, 1.75504964),
        ("source_flagged_lt20_identity", 999, 0.7199223),
        ("no_detected_full_coverage_hit_ge30_identity", 625, 0.7877910),
        ("has_detected_full_coverage_hit_ge30_identity", 1322, 0.55562707),
    ]:
        assert metrics[key]["rows"] == count
        assert metrics[key]["mae_ph"] == pytest.approx(mae)
    assert metrics["ph_at_least_10"]["mean_error_ph"] == pytest.approx(-1.7542419)
    assert metrics["all"]["weighted_mae_ph"] == pytest.approx(1.08249736)
    for model in review.CLAIMS:
        assert not report["model_outputs"][model]["eligible_for_paired_test"]
    assert all(
        v["explicit_model_mentions"] == 0 for v in report["model_outputs"]["local_search"].values()
    )
