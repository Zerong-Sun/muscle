"""Retrospective time screening checks. All unit test identifiers are synthetic."""

from dataclasses import replace
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def screen(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_time_screen")


def _panel(screen):
    rows = {}
    raw = {}
    for i in (1, 2, 3, 4):
        key = str(i)
        rows[key] = screen.registry.Entry(
            oid=key,
            source=key,
            study=key,
            related=key,
            construct=key,
            parent="",
            chains=(key,),
            status="verified",
            endpoint="activity",
            protocol="p",
            condition="c",
            bounds=(0, 1),
            eligible=True,
            year=None,
            dose=True,
            duration=True,
            temperature=True,
            denominator=True,
        )
        raw[key] = {"family_id": key, "unit": "percent", "denominator": "d", "readout_id": "same"}
    return {"1": 2001, "2": 2001, "3": 2014}, rows, raw


def test_never_split_same_year_and_exclude_undated(screen):
    years, rows, raw = _panel(screen)
    summary = screen._screen(years, rows, raw, {})
    assert summary["dated"] == 3 and summary["undated"] == 1
    assert len(summary["date_boundaries"]) == 1
    cut = summary["date_boundaries"][0]
    assert (cut["through"], cut["next_year"]) == (2001, 2014)
    assert cut["earlier"] == 2 and cut["later"] == 1
    assert cut["eligible_isolated_same_readout"] == cut["eligible_with_two_prior_studies"] == 1
    assert screen._screen({}, rows, raw, {})["date_boundaries"] == []


@pytest.mark.parametrize(
    "flag", ["study", "source", "family", "chains", "duplicate", "related", "legacy"]
)
def test_remove_shared_relationships_before_interpreting_later_rows(screen, flag):
    years, rows, raw = _panel(screen)
    legacy = {}
    if flag == "family":
        raw["3"]["family_id"] = "1"
    elif flag == "legacy":
        legacy["3"] = replace(rows["3"], chains=("1",))
    else:
        rows["3"] = replace(rows["3"], **{flag: ("1",) if flag == "chains" else "1"})
    cut = screen._screen(years, rows, raw, legacy)["date_boundaries"][0]
    assert cut["eligible_matching"] == 1
    assert cut["eligible_isolated"] == 0


def test_matching_requires_unit_and_denominator_on_both_sides(screen):
    years, rows, raw = _panel(screen)
    raw["3"]["denominator"] = "other"
    cut = screen._screen(years, rows, raw, {})["date_boundaries"][0]
    assert cut["same_task_unit"] == 1
    assert cut["same_denominator"] == cut["eligible_matching"] == 0
    raw["3"]["unit"] = "relative"
    assert screen._screen(years, rows, raw, {})["date_boundaries"][0]["same_task_unit"] == 0


def test_later_study_excluded_through_bridge_even_if_bridge_not_eligible(screen):
    years, rows, raw = _panel(screen)
    years["4"] = 2014
    rows["4"] = replace(rows["4"], study="3", parent="1", eligible=False)
    cut = screen._screen(years, rows, raw, {})["date_boundaries"][0]
    assert cut["eligible_matching"] == 1
    assert cut["eligible_isolated"] == 0


def test_repeated_cuts_not_summed(screen):
    years, rows, raw = _panel(screen)
    years["2"] = 2010
    rows["2"] = replace(rows["2"], eligible=False)
    report = screen._screen(years, rows, raw, {})
    assert report["boundaries_with_isolated_eligible"] == 2
    assert report["unique_isolated_eligible_by_task"] == {"activity": 1}


def test_explicit_credit_only_no_year_inferred_from_doi(screen, monkeypatch):
    monkeypatch.setattr(screen, "CITATIONS", {})
    monkeypatch.setattr(screen, "CREDITS", {"reviewed": 2010})
    raw = {
        "1": {"source_id": "10.000/2006.name"},
        "2": {"source_id": "reviewed", "rights_basis": "(2010)"},
    }
    assert screen._citation_years(None, {}, raw, {}, {}) == {"2": 2010}
    with pytest.raises(ValueError, match="Conflicting"):
        screen._citation_years(None, {}, raw, {"2": 2009}, {})
    raw["2"]["rights_basis"] = "(2010 or 2011)"
    with pytest.raises(ValueError, match="credit"):
        screen._citation_years(None, {}, raw, {}, {})


def test_local_time_screen_if_available(screen):
    outputs = ROOT / "outputs"
    if not (outputs / "alkaliprotein" / screen.registry.EXTERNAL / "checksums.sha256").exists():
        pytest.skip("Untracked local archives unavailable")
    report = screen.run_audit(outputs)
    primary, extra = report["structured"], report["citation_sensitivity"]
    assert primary["eligible_dated"] == 27 and primary["dated"] == 431
    assert len(primary["date_boundaries"]) == 4
    assert primary["boundaries_with_isolated_eligible"] == 0
    assert extra["eligible_dated"] == 80 and extra["dated"] == 532
    assert len(extra["date_boundaries"]) == 13
    assert extra["boundaries_with_isolated_eligible"] == 6
    assert sum(extra["unique_isolated_eligible_by_task"].values()) == 28
    assert all(
        c["eligible_with_two_prior_studies"] == c["eligible_isolated_same_readout"] == 0
        for c in extra["date_boundaries"]
    )
    panel = report["external_after_exclusion"]
    assert panel["retained"] == sum(panel["by_endpoint"].values()) == 28
    assert panel["clusters"] == 21 and panel["physical_and_chemical"] == 2
    assert panel["all_domains"] == panel["eligible_task_links"] == 0
