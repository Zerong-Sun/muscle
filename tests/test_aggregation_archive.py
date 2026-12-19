"""Check the read-only outputs with both DB engines, including abstentions."""

import json
import sqlite3
from contextlib import closing
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def archive(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("build_aggregation_review")


def test_protocol_and_public_fields(archive):
    assert archive.digest(archive.PROTOCOL) == archive.PLAN_HASH
    rules = {p.name for p in archive.rule_files()}
    assert {"alkali_deamidation_coefficient.py", "deamidation_coefficient_model.json"} <= rules
    assert set(archive.PUBLIC_KEYS) == {"binding", "metadata", "public_endpoints", "external"}
    with pytest.raises(ValueError):
        archive.encoded({"number": float("nan")})


@pytest.mark.parametrize("suffix", [".sqlite", ".duckdb"])
def test_storage_preserves_abstention_and_detects_changes(archive, tmp_path, suffix):
    expected = {
        "coverage": [("raw", "family", 2, 2, 0, 2, 0, 0)],
        "ranking": [("raw", "family", "equal", "incomplete_coverage", *([None] * 6))],
        "within_fold_ch1": [("mean", 4, 0, 4, 0, 0.5, 0.5, None)],
        "interval_mae": [("a", "endpoint", "split", "method", 2, 1, 5.1, None, None)],
        "retrospective_bounds": [("method", 6.0, 5.3)],
        "decisions": [("score", "withhold", "incomplete")],
        "documents": [("scope", "{}", "demo")],
    }
    path = tmp_path / ("test" + suffix)
    archive.save_archive(path, expected)
    expected["ranking"] = []
    with pytest.raises(ValueError, match="mismatch in ranking"):
        archive.check_archive(path, expected)


def test_installed_review(archive):
    if not (archive.REPORT / "review.json").exists():
        pytest.skip("Local archived review not installed")
    d = json.loads((archive.REPORT / "review.json").read_text())
    archive.validate(d)
    tables = archive.tables(d)
    for suffix in ("sqlite", "duckdb"):
        archive.check_archive(archive.REPORT / ("evaluation." + suffix), tables)
    public = json.loads((archive.REPORT / "public-summary.json").read_text())
    assert public == {k: d[k] for k in archive.PUBLIC_KEYS}
    with closing(
        sqlite3.connect((archive.REPORT / "evaluation.sqlite").as_uri() + "?mode=ro", uri=True)
    ) as db:
        assert db.execute("SELECT COUNT(*) FROM ranking WHERE concordance IS NULL").fetchone() == (
            18,
        )
    d["binding"]["scenarios"]["nominal_ph_sensitivity"]["summary"]["max"]["macro"] = 0
    with pytest.raises(ValueError, match="Incorrect aggregation"):
        archive.validate(d)
