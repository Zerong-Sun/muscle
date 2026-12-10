"""Check the published Asn deamidation coefficient model and its query integration."""

import csv
from importlib import import_module
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
WORKED_EXAMPLE = dict(S1=0, S2=0, S3=0, S4=0, S5=1, S6=0, S7=1, S8=0, S9=1, S10=0, S11=1, S12=5)


@pytest.fixture
def coefficient(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("alkali_deamidation_coefficient")


@pytest.fixture
def risk(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("alkali_risk_score")


def test_reproduces_published_hemoglobin_worked_example(coefficient):
    example = coefficient.load_model()["worked_example"]
    result = coefficient.deamidation_coefficient("K", "N", "H", WORKED_EXAMPLE)
    assert result["half_life_days"] == example["half_life_days"] == 10.5
    assert result["structure_exponent_sum"] == pytest.approx(example["expected_exponent_sum"])
    assert round(result["deamidation_coefficient_days"], 2) == example["expected_coefficient_days"]


def test_sequence_rates_keep_measured_and_estimated_bases_apart(coefficient):
    assert coefficient.sequence_half_life("S", "N", "G") == (0.96, "published_pentapeptide_rate")
    assert coefficient.sequence_half_life("P", "N", "I") == (455.0, "published_pentapeptide_rate")
    assert coefficient.sequence_half_life("G", "N", "P") == (500.0, "published_estimate")
    assert coefficient.sequence_half_life("A", "N", "G", glycosylated=True) == (
        500.0,
        "published_estimate",
    )
    assert coefficient.sequence_half_life("N", "N", "G") == (
        None,
        "sequence_context_outside_published_table",
    )


def test_rejects_incomplete_or_contradictory_observations(coefficient):
    with pytest.raises(ValueError, match="exactly S1 through S12"):
        coefficient.deamidation_coefficient("K", "N", "H", {"S7": 1})
    with pytest.raises(ValueError, match="at most one of S1, S2 and S3"):
        coefficient.deamidation_coefficient("K", "N", "H", {**WORKED_EXAMPLE, "S1": 1, "S3": 1})
    with pytest.raises(ValueError, match="S5 is at least one"):
        coefficient.deamidation_coefficient("K", "N", "H", {**WORKED_EXAMPLE, "S5": 0})
    with pytest.raises(ValueError, match="S6 is outside"):
        coefficient.deamidation_coefficient("K", "N", "H", {**WORKED_EXAMPLE, "S6": 3})


def test_query_reports_rates_without_imputing_alkaline_modification(risk, tmp_path):
    case = {
        "case_id": "asn-panel",
        "sequence": "NAKNHGSNGPNPA",
        "conditions": {"ph": 10, "temperature_c": 25, "duration_h": 1},
        "physchem": {
            "deamidation_observations": [
                {
                    "chain_id": "A",
                    "position": 4,
                    "observations": WORKED_EXAMPLE,
                    "source": "fixture",
                }
            ]
        },
    }
    report = risk.build_risk_report(case)
    sites = {
        row["start"]: row["deamidation_coefficient"]
        for row in report["physchem"]["chemical_sites"]
        if row["mechanism"] == "asn_deamidation"
    }
    assert sites[1]["status"] == "chain_terminal_asn"
    assert sites[4]["half_life_days"] == 10.5
    assert round(sites[4]["deamidation_coefficient_days"], 2) == 1.70
    assert sites[8]["pentapeptide"] == "GSNGG"
    assert sites[8]["half_life_days"] == 0.96
    assert sites[8]["status"] == "structure_observations_not_supplied"
    assert sites[11]["half_life_basis"] == "published_estimate"
    assert all(row.get("negative_score") is None for row in report["physchem"]["chemical_sites"])

    output = tmp_path / "risk.tsv"
    risk.write_table([report], output)
    with output.open(encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t")]
    deamidation = [row for row in rows if row["section"] == "physchem_deamidation"]
    assert {row["mechanism_or_axis"] for row in deamidation} == {
        "pentapeptide_half_life",
        "deamidation_coefficient",
    }
    assert all(row["source"].startswith("https://doi.org/10.1073/") for row in deamidation)


def test_observations_must_name_an_asparagine(risk):
    case = {
        "case_id": "wrong-site",
        "sequence": "GANGA",
        "conditions": {"ph": 9},
        "physchem": {
            "deamidation_observations": [
                {"chain_id": "A", "position": 2, "observations": WORKED_EXAMPLE, "source": "x"}
            ]
        },
    }
    with pytest.raises(ValueError, match="must name an Asn"):
        risk.build_risk_report(case)
