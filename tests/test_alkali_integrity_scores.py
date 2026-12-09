"""Checks for raw endpoint preservation and explicitly scoped score policies."""

from importlib import import_module
from pathlib import Path

import pytest


@pytest.fixture
def scores(monkeypatch):
    directory = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
    monkeypatch.syspath_prepend(str(directory))
    return import_module("integrity_scores")


def readout(axis, **overrides):
    entry = {
        "axis": axis,
        "endpoint_id": axis + "_readout",
        "unit": "fraction",
        "reference": "matched untreated construct",
        "prediction": 0.72,
        "evidence_tier": "A",
        "support_status": "supported",
        "condition_id": "example-alkali",
        "measurement_kind": "retained_fraction",
    }
    entry.update(overrides)
    return entry


def test_preserves_over_100_retention_and_raw_endpoint_units(scores):
    function, physical = "function_binding_or_activity", "physical_shape"
    result = scores.build_scorecard(
        [
            readout(function, prediction=124.0, unit="percent"),
            readout(physical, prediction=3.7, unit="degrees_C", measurement_kind="raw"),
        ]
    )
    assert result[function][0]["prediction"] == 124.0
    assert result[function][0]["score_status"] == "prediction_outside_score_range"
    assert result[physical][0]["unit"] == "degrees_C"
    assert result[physical][0]["score"] is None
    assert result["coverage_status"] == "partial"


def test_probability_requires_calibration_and_keeps_uncertainty(scores):
    axis = "physical_shape"
    uncertainty = {"lower": 0.38, "upper": 0.86, "level": 0.9}
    entry = readout(
        axis, unit="probability", measurement_kind="success_probability", uncertainty=uncertainty
    )
    result = scores.build_scorecard([entry])[axis][0]
    assert result["score_status"] == "probability_uncalibrated"
    assert result["uncertainty"] == uncertainty
    result = scores.build_scorecard([{**entry, "calibration_status": "calibrated"}])[axis][0]
    assert result["score"] == {"value": 72.0, "kind": "success_probability"}


def test_lower_is_better_threshold_is_guarded_by_unit_and_reference(scores):
    axis = "function_binding_or_activity"
    row = readout(axis, prediction=6.0, unit="nM", measurement_kind="raw")
    policy = {
        "schema_version": 1,
        "policy_id": "example-binding-thresholds",
        "thresholds": [
            {
                "axis": axis,
                "endpoint_id": row["endpoint_id"],
                "unit": "nM",
                "reference": row["reference"],
                "unfavorable": 10,
                "favorable": 2,
                "basis": "predeclared displacement assay criterion",
            }
        ],
    }
    result = scores.build_scorecard(
        [row, {**row, "reference": "unrelated control"}, {**row, "unit": "uM"}], policy
    )
    assert result[axis][0]["score"]["value"] == 50
    assert all(entry["score"] is None for entry in result[axis][1:])
    assert (
        scores.build_scorecard([{**row, "support_status": "out_of_domain"}], policy)[axis][0][
            "score"
        ]
        is None
    )


def test_site_cannot_complete_global_integrity_or_inherit_function(scores):
    policy = {
        "schema_version": 1,
        "policy_id": "illustrative-components-v1",
        "aggregation": {
            "comparability_basis": "same method family and matched retained fractions",
            "physical_weights": {
                "physical_shape": 0.4,
                "physical_chain": 0.4,
                "physical_assembly": 0.2,
            },
            "integrity_weights": {"physical": 0.6, "chemical": 0.4},
        },
    }
    chemistry = scores.CHEMICAL_AXIS
    physical = [readout(axis) for axis in scores.PHYSICAL_AXES]
    site = readout(chemistry, scope="site", site_id="chain-A:N40")
    function = readout("function_binding_or_activity", prediction=1.0)
    card = scores.build_scorecard([*physical, site, function], policy)
    assert card[chemistry][0]["scope"] == "site"
    assert card[chemistry][0]["score"]["value"] == 72.0
    assert card["coverage_status"] == "partial"
    assert card["application_indices"]["physical"] == pytest.approx(72.0)
    assert card["application_indices"]["integrity"] is None

    global_readout = readout(chemistry, scope="global", prediction=0.5)
    card = scores.build_scorecard([*physical, site, global_readout], policy)
    assert card["function_binding_or_activity"] == []
    assert card["application_indices"]["physical"] == pytest.approx(72.0)
    assert card["application_indices"]["integrity"] == pytest.approx(63.2)
    assert (
        card["application_indices"]
        == scores.build_scorecard([*physical, site, global_readout, function], policy)[
            "application_indices"
        ]
    )
    card = scores.build_scorecard(
        [*physical, {**global_readout, "condition_id": "different-exposure"}], policy
    )
    assert card["application_indices"]["status"] == "incomparable_conditions"
    assert card["application_indices"]["integrity"] is None


def test_local_fragment_score_cannot_supply_whole_chain_component(scores):
    site = {"chain_id": "LC", "start": 93, "end": 94, "sequence": "NP"}
    fragment = readout(
        "physical_chain",
        endpoint_id="cze_ms_fragment_supports_np_cleavage",
        prediction=9964.66,
        unit="Da",
        measurement_kind="raw",
        site=site,
        provenance={"source_observation_id": "liu2024-fig3b-9964d66"},
    )
    whole_chain = readout("physical_chain")
    shape = readout("physical_shape")
    assembly = readout("physical_assembly")
    policy = {
        "schema_version": 1,
        "policy_id": "local-fragment-regression",
        "thresholds": [
            {
                **{key: component[key] for key in ("axis", "endpoint_id", "unit", "reference")},
                "unfavorable": 10_000 if component is fragment else 0,
                "favorable": 0 if component is fragment else 1,
                "basis": "Regression fixture only",
            }
            for component in (fragment, whole_chain, shape, assembly)
        ],
        "aggregation": {
            "comparability_basis": "Fixture for a whole-construct application score",
            "physical_weights": {
                "physical_shape": 0.4,
                "physical_chain": 0.4,
                "physical_assembly": 0.2,
            },
            "integrity_weights": {"physical": 0.6, "chemical": 0.4},
        },
    }

    card = scores.build_scorecard([fragment, shape, assembly], policy)
    local = card["physical_chain"][0]
    assert local["site"] == site
    assert local["provenance"] == fragment["provenance"]
    assert local["prediction"] == 9964.66
    assert local["score"]["kind"] == "application_threshold"
    assert card["application_indices"]["physical"] is None
    assert card["application_indices"]["status"] == "missing_or_ambiguous_components"

    complete = scores.build_scorecard([fragment, whole_chain, shape, assembly], policy)
    assert complete["application_indices"]["physical"] == pytest.approx(72)
    assert (
        complete["application_indices"]["inputs"]["physical_chain"]["endpoint_id"]
        == (whole_chain["endpoint_id"])
    )
