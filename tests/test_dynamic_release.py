"""A1/A2 release invariants. No test reads a private evaluation key or the assay database."""

import csv
import json

import pyarrow.parquet as pq
import pytest

from molecular_dynamics.database.frontier.a1.v1 import benchmark as b
from molecular_dynamics.database.frontier.a1.v1 import run, scoring
from molecular_dynamics.database.frontier.a2.v1 import audit, records

REL = "results/2026-12-29/run-01"
BLIND = b.HERE / REL
INDEX = audit.HERE / REL


def test_unchanged_releases():
    assert run.verify(BLIND)["passed"]
    assert audit.run(INDEX, verify=True)["valid"] == {
        "valid_structure": 4477,
        "valid_population": 0,
        "valid_time": 735,
        "valid_force": 0,
    }


def test_public_split_does_not_overlap_regression_or_export_answers():
    split = run.public_checks(BLIND)
    hidden = [r for r in split["cases"] if r["task"] == "discovery"]
    exposed = [r for r in split["cases"] if r["task"] == "path"]
    assert len(hidden) == 12 and len(exposed) == 6
    assert all("b_nm" not in r and len(r["a_nm"]) == len(r["residue_ids"]) for r in hidden)
    assert all("b_nm" in r and len(r["b_nm"]) == len(r["a_nm"]) for r in exposed)
    hashes = pq.read_table(INDEX / "records.parquet", columns=["sequence_hash"])
    assert (
        b.check_exposure(split, hashes.column(0).unique().to_pylist())
        == "no_declared_exact_overlap"
    )
    assert b.check_exposure(split, None) == "not_declared"
    with pytest.raises(ValueError, match="training overlap"):
        b.check_exposure(split, [b.checksum(hidden[0]["sequence"].encode())])


def test_contaminated_panel_rejected_even_after_renaming():
    with (b.HERE / "exclusions.csv").open() as stream:
        row = next(csv.DictReader(stream))
    for name, sha in ((row["pdb"].lower(), "x"), ("renamed", row["structure_sha256"])):
        with pytest.raises(ValueError, match="prior panel overlap"):
            b.check_panel_overlap({"sources": {name: {"sha256": sha}}})


def test_freeze_rejects_tamper_before_opening_key(tmp_path):
    frozen = tmp_path / "locked.json"
    submission = BLIND / "public/template.json"
    receipt = b.freeze(BLIND, submission, frozen)
    assert receipt == b.checksum(frozen.read_bytes())
    with pytest.raises(FileExistsError):
        b.freeze(BLIND, submission, frozen)
    frozen.chmod(0o600)
    frozen.write_bytes(frozen.read_bytes() + b" ")
    with pytest.raises(ValueError, match="prediction changed"):
        b.score(BLIND, tmp_path / "absent", frozen, receipt)


def test_geometry_passage_jitter_and_repeated_frame_controls():
    assert all(scoring.check_geometry().values())
    split = run.public_checks(BLIND)
    rows = b.template(split)
    scoring.validate_submission(split, rows)
    with pytest.raises(ValueError, match="duplicate"):
        scoring.validate_submission(split, rows[:-1] + rows[:1])
    with pytest.raises(ValueError, match="one row per case"):
        scoring.validate_submission(split, rows[:-1])
    rows[0]["condition"] = "MISMATCH"
    with pytest.raises(ValueError, match="condition mismatch"):
        scoring.validate_submission(split, rows)
    rows = b.template(split)
    rows[0]["prediction_nm"] = [[float("nan")] * 3] * len(split["cases"][0]["a_nm"])
    with pytest.raises(ValueError, match="shape or values"):
        scoring.validate_submission(split, rows)
    rows = b.template(split)
    rows[0]["cost"]["amount"] = 12.0
    with pytest.raises(ValueError, match="paired"):
        scoring.validate_submission(split, rows)


def test_readback_and_ancestry():
    data = pq.read_table(INDEX / "records.parquet")
    rows = data.to_pylist()
    assert len(audit.attack_checks(rows)) == 10
    assert all(r["condition_id"] is None and r["ph_missing"] for r in rows)
    assert all(r["transition_time_ps"] is None for r in rows)
    assert len({r["family"] for r in rows if r["family"]}) == 4
    # Changing a whole domain must also fail when another domain shares its family.
    moved = [dict(r, split="test") if r["domain"] == "1kwgA03" else r for r in rows]
    with pytest.raises(ValueError, match="split leakage"):
        records.validate(moved)
    assert sum(r["frames"] for r in rows if r["valid_contacts"]) == 50000
    assert json.loads((INDEX / "audit.json").read_bytes())["rows"] == len(rows)


def test_changed_locator_cannot_survive_parquet_readback(tmp_path):
    original = pq.read_table(INDEX / "records.parquet")
    changed = original.to_pylist()
    changed[0]["offset"] += 1
    path = tmp_path / "changed.parquet"
    pq.write_table(records.pa.Table.from_pylist(changed, schema=records.SCHEMA), path)
    with pytest.raises(ValueError, match="source or record changed"):
        audit.read_checked(path, original)
