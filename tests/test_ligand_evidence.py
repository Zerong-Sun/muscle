"""Retrospective aggregation checks use anonymous comparisons and frozen snapshots."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    pytest.importorskip("duckdb")
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_ligand_evidence")


@pytest.fixture
def reports(audit):
    if not all((audit.BASE / k / "manifest.json").is_file() for k in audit.SNAPS):
        pytest.skip("Local evidence archives not installed")
    return audit.compute()


def test_dependence(audit):
    assert audit.order_reference([(0, 1), (1, 2)])["agreement_histogram"] == [1, 4, 1]
    assert audit.order_reference([(0, 1), (2, 3)])["all_agree_share"] == 0.25
    with pytest.raises(ValueError):
        audit.order_reference([(1, 1)])


def test_coverage_intersection(audit):
    base = dict(
        study_id="s",
        task_id="t",
        label_kind="point",
        evidence_role="direct",
        parent_id="",
        candidate_status="evidence_only",
        duplicate_of="",
    )
    rows = [dict(base, construct_id="x"), dict(base, construct_id="y", label_kind="qualitative")]
    z = audit.summarize(rows, {"x": "reference_only", "y": "verified_complete"})
    assert z["direct_points"] == z["verified_complete_rows"] == 1
    assert z["verified_complete_direct_points"] == 0


def test_public_release(audit, reports):
    public, private = reports
    assert audit.encoded(public) == (audit.PUBLIC / "summary.json").read_text()
    assert not any(
        k in audit.encoded(public)
        for k in (
            "more_durable",
            "sequence_sha256",
            "parent_top_sites",
            "archive_digests",
            "input_path",
            "/Users/",
            "domain_macro",
        )
    )
    assert public["data"]["families"]["all_selected"]["observations"] == 453
    assert private["local"]["families"]["all_selected"]["observations"] == 483
    assert public["data"]["ch1"] == private["local"]["ch1"]
    assert public["data"]["ch1"]["unequal_pairs"] == 118


def test_rounding(reports):
    k = reports[0]["data"]["kappa_capacity_audit"]
    assert k["derived"] == k["derived_verified"] == 15
    assert k["reported_with_pair"] == 21
    assert k["outside_assumed_rounding_envelope"] == {"0": 6, "0.05": 3, "0.1": 2, "0.5": 0}


def test_local_ordinal(reports):
    old = reports[1]["old"]
    assert old["protein_g"]["agreement_histogram"] == [7, 32, 42, 32, 7]
    assert old["protein_l"]["share_largest"] == pytest.approx(345 / 395)


def test_database(audit, reports, tmp_path):
    result = audit.database(tmp_path, audit.tables(*reports))
    assert result["reports"] == 2
    assert result["endpoints"] == 19
    assert json.loads(audit.encoded(reports[0])) == reports[0]


def test_reject_unverified(audit, tmp_path):
    p = tmp_path / "input"
    p.write_text("{}")
    with pytest.raises(ValueError, match="Changed input"):
        audit.pinned(p, "bad")
