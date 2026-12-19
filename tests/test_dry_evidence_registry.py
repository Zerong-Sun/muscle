"""Only synthetic quality records and optional read-only archive checks."""

import json
import sqlite3
from contextlib import closing
from dataclasses import replace
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def registry(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    import dry_evidence_registry

    return dry_evidence_registry


@pytest.fixture
def entry(registry):
    return registry.Entry(
        oid="private-obs",
        source="private-src",
        study="private-study",
        related="private-group",
        construct="private-construct",
        parent="private-parent",
        chains=("private-hash",),
        status="reference_only",
        endpoint="private-endpoint",
        protocol="p",
        condition="c",
        bounds=(1.234567, 2),
        eligible=False,
        year=None,
        dose=True,
        duration=True,
        temperature=True,
        denominator=True,
    )


def test_public_construct_change_does_not_change_identity(registry, entry):
    base = {"id": entry}
    public = {"id": replace(entry, construct="other", chains=())}
    raw = {"id": {"construct_id": "a", "study_id": "s", "value": "0"}}
    released = {"id": dict(raw["id"], construct_id="b")}
    result = registry._compare(base, public, {}, {}, raw, released)
    assert result["public_construct_key_changed"] == result["public_newly_linked_chain"] == 1
    released["id"]["value"] = "1"
    with pytest.raises(ValueError, match="Nonidentical"):
        registry._compare(base, public, {}, {}, raw, released)


def test_duplicate_and_unknown_identifiers_rejected(registry):
    for ids in (["a", "a"], [""]):
        with pytest.raises(ValueError, match="Ambiguous"):
            registry._unique([{"id": k} for k in ids], "id")


def test_intervals_and_reading_uncertainty(registry):
    assert registry._bounds({"value": "0"}) == (0, 0)
    assert registry._bounds({"value": "", "lower": "", "upper": "1"}) == (-float("inf"), 1)
    approx = dict(value="8", reading_min="7", reading_max="10", unit="u", reading_unit="u")
    assert registry._bounds(approx) == (7, 10)
    with pytest.raises(ValueError):
        registry._bounds(dict(approx, reading_unit="wrong"))
    with pytest.raises(ValueError):
        registry._bounds({"value": "nan"})


def test_distinct_pair_rules(registry, entry):
    other = replace(entry, oid="b", chains=("second",), bounds=(2, 3))
    rows = {"a": entry, "b": other}
    assert registry._pairs(rows)["resolved"] == 0  # intervals touching at 2
    rows["b"] = replace(other, bounds=(3, 4), temperature=False)
    result = registry._pairs(rows)
    assert result["resolved"] == result["resolved_with_common_parent"] == 1
    assert result["resolved_with_numeric_exposure"] == 0
    for change in (
        dict(chains=entry.chains),
        dict(condition="other"),
        dict(denominator=False),
        dict(duplicate="a"),
        dict(chains=()),
    ):
        assert registry._pairs({"a": entry, "b": replace(other, **change)})["pairs"] == 0
    assert registry._pairs(rows | {"c": replace(other, oid="c")})["pairs"] == 0


def test_related_study_isolation_is_transitive(registry, entry):
    old = replace(entry, source="seen", study="seen", chains=("prior",))
    ext = {
        "1": replace(entry, study="seen", related="A"),
        "2": replace(entry, study="b", related="A", chains=("chain-B",)),
        "3": replace(entry, study="c", related="B", chains=("chain-B",)),
        "4": replace(entry, study="d", related="C", chains=("chain-C",)),
    }
    summary, flags = registry._isolation({"x": old}, {}, ext, {}, [])
    assert summary["main_source"] == 1 and summary["main_chain"] == 0
    assert summary["linked_to_prior_evidence"] == 3
    assert summary["after_group_exclusion"]["observations"] == 1
    assert not flags["4"]["linked_to_prior_evidence"]


def test_supplemental_link_needs_matching_units_time_and_value(registry):
    r = dict(
        study_group="doi",
        endpoint="A B",
        unit="unit",
        value="10",
        temperature_reported="[22, 28]",
        pH="9",
        duration_h="12",
    )
    ref = dict(
        study_id="DOI",
        endpoint="a_b",
        unit="unit",
        value="10.0",
        incubation_c_lower="22",
        incubation_c_upper="28",
        exposure_ph="9",
        exposure_hours="12",
    )
    assert registry._supplement_matches(r, ref)
    for k in ("duration_h", "pH", "value", "study_group", "unit", "endpoint"):
        assert not registry._supplement_matches(dict(r, **{k: "99"}), ref)


def test_registry_has_no_raw_evidence(registry, entry):
    with closing(sqlite3.connect(":memory:")) as db:
        registry._index(db, {"a": {entry.oid: entry}}, {}, {"checks": {}})
        sql = "\n".join(db.iterdump())
        assert "private-" not in sql and "1.234567" not in sql


def test_reject_unrelated_database(registry, tmp_path):
    path = tmp_path / "existing.sqlite"
    with closing(sqlite3.connect(path)) as db:
        db.execute("CREATE TABLE existing(value TEXT)")
    before = path.read_bytes()
    with pytest.raises(ValueError, match="unrelated"):
        registry.build_registry(tmp_path, path)
    assert path.read_bytes() == before


def test_local_snapshot_if_available(registry, tmp_path):
    outputs = ROOT / "outputs"
    if not (outputs / "alkaliprotein" / registry.EXTERNAL / "checksums.sha256").is_file():
        pytest.skip("Local untracked archives unavailable")
    path = tmp_path / "dry.sqlite"
    report = registry.build_registry(outputs, path)
    assert report == registry.run_audit(outputs)
    assert report["archives"]["local"]["observations"] == 3942
    assert report["archives"]["eligible"]["distinct_chain_sets"] == 48
    assert report["overlap"]["public_in_local"] == 3522
    assert report["overlap"]["legacy_in_local"] == 245
    assert report["overlap"]["explicit_duplicate_links"] == 15
    assert report["pairs"]["eligible"]["resolved"] == 165
    assert report["pairs"]["external"]["pairs"] == 0
    assert report["independence"]["supplemental_measurement_match"] == 2
    assert report["independence"]["linked_to_prior_evidence"] == 36
    assert report["independence"]["after_group_exclusion"]["observations"] == 28
    assert report["independence"]["linked_enzyme_subset"] == 7
    with closing(sqlite3.connect(path)) as db:
        assert db.execute("PRAGMA integrity_check").fetchone() == ("ok",)
        assert db.execute(
            "SELECT count(*),count(distinct record_key) FROM evidence"
        ).fetchone() == (7780, 4006)
        assert db.execute(
            "SELECT sum(linked_to_prior_evidence) FROM external_checks"
        ).fetchone() == (36,)
        assert {k: json.loads(v) for k, v in db.execute("SELECT * FROM summary")} == report
