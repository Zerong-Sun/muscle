"""Reporting and input validation using synthetic unit scores."""

import math
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"


@pytest.fixture
def coordinator(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("mechanisms.coordinator")


def site(start, score, **extra):
    return {"start": start, "applied": score is not None, "score": score, **extra}


def result(scores, *sites, unit="residue"):
    return SimpleNamespace(
        unit_scores=scores,
        protein_score=math.fsum(scores) / len(scores) if scores else None,
        sites=sites,
        unit=unit,
    )


@pytest.mark.parametrize("invalid", [False, 0, "", [], ()])
def test_only_none_and_an_empty_object_mean_missing_exposure(coordinator, invalid):
    assert coordinator.normalize_exposure() == coordinator.normalize_exposure({})
    with pytest.raises(ValueError, match="object"):
        coordinator.normalize_exposure(invalid)


def test_coverage_counts_unique_applied_units_by_evidence(coordinator):
    entries = [
        site(1, 0.1),
        site(1, 0.2),
        site(2, None),
        site(3, 0.8, basis="no_deamidation_or_isomerization_entry+geometry"),
        site(4, 0.9, basis="successor_outside_published_table"),
        site(5, 1.2, half_life_days=coordinator.UNSPECIFIED_DAYS),
        site(6, 1.0, applied=False),
    ]
    row = result([0.2, 0.3, 0.8, 0.9, 1.2, 0.3], *entries)
    assert coordinator.module_coverage(row) == pytest.approx(1 / 6)
    assert coordinator.module_coverage(result([])) is None
    assert coordinator.module_coverage(result([0.8])) == 0


def test_no_evidence_does_not_name_a_module_or_report_a_prior(coordinator):
    rows = {code: result([0.4]) for code in coordinator.MODULES}
    prior = coordinator.chemical_prior(rows)
    assert prior["score"] is prior["module"] is None
    assert prior["attribution"] == "no_evidence"
    assert prior["max_modules"] == []
    assert prior["status"] == "ranking_prior_not_calibrated"
    assert all(row.protein_score == 0.4 for row in rows.values())
    display = coordinator.residue_prior(1, rows)[0]
    assert display == {"position": 1, "score": 0.4, "module": None, "max_modules": []}


def test_unsupported_floor_cannot_outrank_a_supported_score(coordinator):
    rows = {"M1": result([0.1], site(1, 0.1)), "M2": result([0.4])}
    prior = coordinator.chemical_prior(rows)
    assert prior["score"] == 0.1
    assert prior["module"] == "M1"
    assert prior["attribution"] == "unique"
    assert prior["prior_driven_by_coverage"] is False


def test_zero_coverage_differs_from_no_reference_denominator(coordinator):
    other = result([0.8], site(1, 0.8))
    prior = coordinator.chemical_prior({"M1": result([0.4]), "M3": other})
    assert prior["prior_driven_by_coverage"] is True
    missing = coordinator.chemical_prior({"M1": result([]), "M3": other})
    assert missing["prior_driven_by_coverage"] is False


def test_ties_are_order_independent_and_repeated_bonds_do_not_vote_twice(coordinator):
    rows = {
        "M1": result([0.8] * 3, site(1, 0.8), site(3, 0.8)),
        "M2": result([0.8] * 2, site(1, 0.8), site(2, 0.8), unit="peptide_bond"),
        "M3": result([0.4] * 3),
        "M4": result([0.4] * 3),
    }
    prior = coordinator.chemical_prior(rows)
    assert prior == coordinator.chemical_prior(dict(reversed(rows.items())))
    assert prior["score"] == pytest.approx(0.8)
    assert prior["module"] is None
    assert prior["attribution"] == "tie"
    assert prior["max_modules"] == ["M1", "M2"]
    display = coordinator.residue_prior(3, rows)
    assert [row["module"] for row in display] == [None, "M2", None]
    assert display[0]["max_modules"] == display[2]["max_modules"] == ["M1", "M2"]


def test_geometry_source_survives_summary(coordinator, monkeypatch):
    common = import_module("mechanisms.common")
    for code, module in zip(
        coordinator.MODULES,
        (
            coordinator.m1_deamidation,
            coordinator.m2_cleavage,
            coordinator.m3_elimination,
            coordinator.m4_crosslink_oxidation,
        ),
        strict=True,
    ):
        stub = common.ModuleResult(
            module=code,
            name=code,
            unit="residue",
            status="scored",
            protein_score=0.4,
            unit_scores=[0.4],
            sites=[site(1, 0.4, basis="successor_outside_published_table")],
            sources=[],
        )
        monkeypatch.setattr(module, "score_sequence", lambda *args, stub=stub, **kwargs: stub)
    report = coordinator.score_construct("A", geometry={1: {"example": True}})
    summary = coordinator.summarize(report)
    assert report["structure"] == summary["structure"] == "external_geometry"
    assert report["geometry_source"] == summary["geometry_source"] == "external"
    assert summary["modules"]["M1"]["applied_site_count"] == 1
    assert summary["modules"]["M1"]["covered_unit_count"] == 0
    assert summary["modules"]["M1"]["top_sites"] == []
    assert coordinator.score_construct("A", geometry={})["structure"] == "sequence_only"
