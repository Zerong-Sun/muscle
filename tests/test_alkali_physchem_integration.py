"""Exercise the calculation layer through the signed report and pH CLI."""

import csv
import json
import os
import subprocess
import sys
from hashlib import sha256
from importlib import import_module
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"


@pytest.fixture
def risk(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("alkali_risk_score")


def test_d24_supports_charge_and_region_without_imputing_scission(risk):
    case = {
        "case_id": "D24",
        "sequence": "D" * 24,
        "conditions": {"ph": 10, "duration_h": 1, "temperature_c": 25},
        "include_total": True,
    }
    original = risk.build_risk_report(case)
    calculated = risk.build_risk_report({**case, "physchem": {}})
    descriptor = calculated.pop("physchem")

    assert calculated == original
    assert descriptor["charge"]["chains"]["A"]["net_charge_e"] == pytest.approx(-24.9968, abs=0.001)
    (region,) = descriptor["local_charge_windows"]
    assert (region["start"], region["end"]) == (1, 24)
    assert region["sidechain_charge_e"] == pytest.approx(-24, abs=0.001)
    assert descriptor["backbone_candidates"] == []
    assert descriptor["kinetics"]["matched"] == []
    assert calculated["indices"]["total"]["negative_score"] is None


def test_sequence_rules_are_local_and_use_actual_exposure(risk):
    case = {
        "case_id": "sites",
        "sequence": "ACNGNSNPQDG",
        "physchem": {
            "ionic_species": [
                {"ion": "Na+", "molar": 0.15, "charge": 1},
                {"ion": "Cl-", "molar": 0.15, "charge": -1},
            ],
        },
        "conditions": {"ph": 10, "temperature_c": 25, "duration_h": 1},
    }
    calculation = risk.build_risk_report(case)["physchem"]
    (first, *_) = calculation["chemical_sites"]
    assert (first["motif"], first["start"], first["review_priority"]) == ("NG", 3, -2)
    assert all(row["negative_score"] is None for row in calculation["chemical_sites"])
    (ns,) = calculation["backbone_candidates"]
    assert (ns["start"], ns["end"], ns["sequence"]) == (5, 6, "NS")
    assert calculation["ionic_strength"]["molar"] == pytest.approx(0.15)

    ammonia = {**case, "conditions": {**case["conditions"], "alkali": "ammonia"}}
    candidates = risk.build_risk_report(ammonia)["physchem"]["backbone_candidates"]
    assert {row["sequence"] for row in candidates} == {"NS", "NP"}
    acid = {**case, "conditions": {**case["conditions"], "ph": 5}}
    assert risk.build_risk_report(acid)["physchem"]["backbone_candidates"] == []


def test_ionic_strength_extreme_inputs_produce_finite_values_or_validation_errors(risk):
    case = {
        "case_id": "ionic-strength",
        "sequence": "AC",
        "conditions": {"ph": 10},
        "physchem": {
            "ionic_species": [
                {"ion": "Na+", "molar": 1e308, "charge": 1},
                {"ion": "Cl-", "molar": 1e308, "charge": -1},
            ]
        },
    }
    assert risk.build_risk_report(case)["physchem"]["ionic_strength"]["molar"] == 1e308
    case["physchem"]["ionic_species"][0]["charge"] = 10**1000
    with pytest.raises(ValueError, match="ionic_species.charge must be a finite number"):
        risk.build_risk_report(case)
    case["physchem"]["ionic_species"][0]["charge"] = 100
    with pytest.raises(ValueError, match="numeric range"):
        risk.build_risk_report(case)


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("chains", [None], "chains must be a nonempty list of objects"),
        ("conditions", {"ph": 10**1000}, "ph must be a finite number"),
        ("endpoints", [None], "endpoints must be a list of objects"),
    ],
)
def test_risk_report_rejects_invalid_input_at_its_boundary(risk, field, value, message):
    case = {"case_id": "malformed", "physchem": {}, field: value}
    if field != "chains":
        case["sequence"] = "AC"
    with pytest.raises(ValueError, match=message):
        risk.build_risk_report(case)


def test_model_free_cli_runs_without_models_and_reports_scoped_rate(tmp_path):
    query, output, points, table = [
        tmp_path / filename
        for filename in (
            "query.json",
            "result.json",
            "points.tsv",
            "site-and-endpoint.tsv",
        )
    ]
    terms = {"n": "free amine", "c": "free carboxyl"}
    form = "synthetic numeric check"
    exposure = {"ph": 9, "temperature_c": 25, "buffer": "phosphate", "buffer_molar": 0.05}
    recovery = {"measurement_state": "during_exposure", "recovery_protocol": {}}
    record = {
        "rate_id": "arithmetic-check",
        "model": "irreversible_first_order",
        "reference": "same_construct_initially_unchanged",
        "endpoint": "chemical_site",
        "reaction": "asn_deamidation",
        "site": {"chain_id": "A", "start": 2, "end": 2, "sequence": "N"},
        "construct": {
            "construct_id": "example",
            "molecular_form": form,
            "chains": {
                "A": {
                    "sequence_sha256": sha256(b"ANG").hexdigest(),
                    "copy": 1,
                    "termini": terms,
                }
            },
        },
        "exposure": exposure,
        **recovery,
        "time_range_h": [0, 5],
        "rate_per_h": 0.2,
        "source": {
            "url": "https://example.invalid/synthetic-check",
            "locator": "Test fixture",
            "quantity": "unmodified_site_molar_fraction",
        },
    }
    query.write_text(
        json.dumps(
            [
                {
                    "case_id": "scan",
                    "construct_id": "example",
                    "molecular_form": form,
                    "chains": [{"chain_id": "A", "sequence": "ANG", "copy": 1, "termini": terms}],
                    "ph_values": [10, 9],
                    "conditions": {
                        **{k: v for k, v in exposure.items() if k != "ph"},
                        "duration_h": 2,
                    },
                    **recovery,
                    "include_total": True,
                    "physchem": {"kinetics": [record]},
                }
            ]
        ),
        encoding="utf-8",
    )
    subprocess.run(
        [
            sys.executable,
            "-S",
            str(SCRIPTS / "ph_tolerance_profile.py"),
            "--physchem-only",
            "--cases",
            str(query),
            "--models",
            str(tmp_path / "not-found.json"),
            "--views",
            str(tmp_path / "no-views"),
            "--output",
            str(output),
            "--points-tsv",
            str(points),
            "--risk-tsv",
            str(table),
        ],
        check=True,
        capture_output=True,
        text=True,
        # The no-model entry point must work with only the standard library installed.
        env={key: value for key, value in os.environ.items() if key != "PYTHONPATH"},
    )

    result = json.loads(output.read_text())
    assert "model_bundle_sha256" not in result
    first, second = result["profiles"][0]["points"]
    assert [row["ph"] for row in (first, second)] == [9, 10]
    (local,) = first["physchem"]["kinetics"]["matched"]
    assert local["retained_fraction"] == pytest.approx(0.670320046)
    assert local["negative_score"] == pytest.approx(-32.9679954)
    assert second["physchem"]["kinetics"]["status"] == "no_applicable_rates"
    with points.open(newline="") as handle:
        assert [float(row["ph"]) for row in csv.DictReader(handle, delimiter="\t")] == [9, 10]
    with table.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    scores = [row for row in rows if row["section"] == "physchem_kinetics"]
    assert len(scores) == 1 and scores[0]["start"] == "2"
    assert all(not row["negative_score"] for row in rows if row["section"] == "construct_index")
