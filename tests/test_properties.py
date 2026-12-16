"""Validate both the portable example and the evidence/training boundary."""

import json
from pathlib import Path

import duckdb
import pytest
from pydantic import ValidationError

from properties.database import Assay, Features, build, validate_groups
from properties.release import package
from properties.train import metrics, pairs, predict, train

EXAMPLE = Path(__file__).resolve().parents[1] / "properties/examples/synthetic.jsonl"


def records():
    return [Assay.model_validate_json(line) for line in EXAMPLE.read_text().splitlines()]


@pytest.mark.parametrize(
    "patch",
    [
        {"upper": 0},
        {"linkage": "none"},
        {"linkage_ref": None},
        {"sample_id": None},
        {"md_run_id": None},
        {"chemical_assay": None},
        {"temperature_c": float("nan")},
        {"duration_h": -1},
        {"pressure_mpa": 0},
        {"sequence": "?"},
    ],
)
def test_invalid_measurements(patch):
    with pytest.raises(ValidationError):
        Assay(**{**records()[0].model_dump(), **patch})


@pytest.mark.parametrize("key", ["family_id", "parent_id", "sequence", "study_id", "md_run_id"])
def test_leakage(key):
    a, _, b, *_ = records()
    with pytest.raises(ValueError, match="leakage"):
        validate_groups([a, b.model_copy(update={key: getattr(a, key)})])


def test_pairing():
    a, b, *_ = records()
    assert list(pairs([a, b])) == [(1, 0, 8.0, 10.0)]
    assert not list(pairs([a, b.model_copy(update={"lower": a.upper})]))
    for k in ["parent_id", "batch_id", "readout_id", "exposure_id", "denominator", "unit"]:
        assert not list(pairs([a, b.model_copy(update={k: "other"})]))
    with pytest.raises(ValueError, match="replicates"):
        list(pairs([a, a]))
    censored = b.model_copy(update={"upper": None})
    m = metrics([a, censored], [50, 99])
    assert m["interval_mae"] == m["gap_interval_mae"] == 0
    assert m["order_agreement"] == 1


@pytest.mark.parametrize(
    "mode", ["condition", "interaction", "composition", "joint", "md", "joint_md"]
)
def test_training_roundtrip(tmp_path, mode):
    db = tmp_path / "db.duckdb"
    build(db, extra=EXAMPLE)
    out = tmp_path / "run"
    report = train(db, out, "synthetic_activity", mode)
    assert report["rows"] == 6
    assert report["groups"] == 3
    assert report["metrics"]["ordered_pairs"] == 3
    assert all(f["train"] == 4 and f["test"] == 2 for f in report["folds"])
    model = json.loads((out / "model.json").read_text())
    query = Features.model_validate_json(EXAMPLE.with_name("query.jsonl").read_text())
    assert len(predict(model, query)) == (3 if mode.startswith("joint") else 1)
    assert len(json.loads((out / "heldout.json").read_text())) == 6


def test_fail_closed(tmp_path):
    db = tmp_path / "db.duckdb"
    build(db, extra=EXAMPLE)
    with duckdb.connect(str(db)) as con:
        con.execute("""UPDATE assays SET chemical_pct=NULL, chemical_assay=NULL,
                     monomer_pct=NULL, physical_assay=NULL,
                     md_run_id=NULL, md_contact_fraction=NULL""")
    with pytest.raises(ValueError, match="No linked"):
        train(db, tmp_path, "synthetic_activity", "joint")
    with pytest.raises(ValueError, match="Missing MD"):
        train(db, tmp_path, "synthetic_activity", "md")
    invalid = tmp_path / "bad.jsonl"
    invalid.write_text("{}\n")
    with pytest.raises(ValidationError):
        build(db, extra=invalid)
    with duckdb.connect(str(db), read_only=True) as con:
        assert con.execute("select count(*) from assays").fetchone() == (6,)
    (tmp_path / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="reviewed"):
        package(tmp_path, tmp_path / "hub")


def test_partial_labels(tmp_path):
    db = tmp_path / "db.duckdb"
    build(db, extra=EXAMPLE)
    with duckdb.connect(str(db)) as con:
        con.execute("""UPDATE assays SET chemical_pct=NULL, chemical_assay=NULL
                     WHERE observation_id='synthetic-0-0'""")
    train(db, tmp_path, "synthetic_activity", "joint", auxiliary="chemical")
    assert json.loads((tmp_path / "model.json").read_text())["targets"] == [
        "primary",
        "chemical_pct",
    ]
