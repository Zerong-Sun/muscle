"""Test signed risks, residue windows and limits on scoring unsupported constructs."""

import csv
import json
from importlib import import_module
from pathlib import Path

import pytest


@pytest.fixture
def risk(monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
    monkeypatch.syspath_prepend(str(scripts))
    return import_module("alkali_risk_score")


def case(**overrides):
    return {
        "case_id": "example",
        "sequence": "ACDENGKTLMRSVFY",
        "conditions": {
            "condition_id": "exposure-pH10",
            "ph": 10,
            "temperature_c": 25,
            "duration_h": 1,
        },
        "include_total": True,
        **overrides,
    }


def endpoint(axis, retained=0.9, **overrides):
    return {
        "axis": axis,
        "endpoint_id": f"synthetic-{axis}",
        "unit": "fraction",
        "scope": "global" if axis == "chemical_global_or_site" else "endpoint",
        "reference": "matched untreated construct",
        "condition_id": "exposure-pH10",
        "support_status": "supported",
        "measurement_kind": "retained_fraction",
        "prediction": retained,
        "calibration_status": "measured",
        "provenance": {"source_observation_id": "synthetic-test-only"},
        **overrides,
    }


def test_polyaspartate_produces_review_windows_and_abstains(risk):
    row = endpoint(risk.FUNCTION_AXIS, calibration_status="calibrated", model_id="synthetic")
    report = risk.build_risk_report(case(sequence="D" * 24, endpoints=[row]))
    assert report["sequence_support"] == "composition_out_of_domain"
    assert report["composition"][0]["acidic_residue_fraction"] == 1
    assert report["indices"]["total"]["negative_score"] is None
    assert report["endpoints"][0]["status"] == "composition_out_of_domain"
    annotations = report["sequence_annotations"]
    assert {(r["start"], r["end"]) for r in annotations} == {(1, 24)}
    assert {r["mechanism_or_axis"] for r in annotations} == {
        "acidic_composition_window",
        "repetitive_sequence",
    }
    assert all(r["negative_score"] is None for r in annotations)


@pytest.mark.parametrize(
    ("observed", "expected"),
    [
        ({"lower": 84, "upper": 103, "upper_inclusive": False}, (-16, 0, True)),
        ({"lower": 84, "upper": 100, "upper_inclusive": False}, (-16, 0, False)),
        ({"lower": 84, "upper": None, "upper_inclusive": False}, (-16, 0, True)),
        ({"lower": 100, "lower_inclusive": False, "upper": 103}, (0, 0, True)),
        ({"lower": 110, "upper": 115}, (0, 0, True)),
    ],
)
def test_measured_activity_interval_retains_information_above_reference(risk, observed, expected):
    measurement = endpoint(
        risk.FUNCTION_AXIS,
        retained=None,
        unit="percent",
        reference="same_construct_untreated",
        observation_bounds=observed,
    )
    report = risk.build_risk_report(case(endpoints=[measurement]))
    (reading,) = report["endpoints"]
    assert reading["observation_bounds"]["upper"] == observed["upper"]
    assert reading["status"] == "scored_interval"
    score = report["indices"]["function"]["negative_score_bounds"]
    lower, upper, upper_closed = expected
    assert score["lower"] == pytest.approx(lower)
    assert score["upper"] == pytest.approx(upper)
    assert score["lower_inclusive"] is True
    assert score["upper_inclusive"] is upper_closed
    assert report["indices"]["total"]["partial_score_bounds"]["known_weight_fraction"] == 0.4


def test_measured_activity_activation_does_not_score_an_impossible_physical_fraction(risk):
    original = endpoint(risk.FUNCTION_AXIS, 1.24, reference="same_construct_untreated")
    inputs = [
        original,
        {**original, "axis": "physical_chain", "endpoint_id": "fraction-of-full-length"},
        {
            **original,
            "axis": "physical_assembly",
            "endpoint_id": "fraction-intact-complex",
            "prediction": None,
            "observation_bounds": {"lower": 0.84, "upper": 1.03},
        },
    ]
    report = risk.build_risk_report(case(endpoints=inputs))
    activity, chain, assembly = report["endpoints"]
    assert activity["prediction"] == 1.24 and activity["negative_score"] == 0
    assert chain["prediction"] == 1.24 and chain["negative_score"] is None
    assert assembly["negative_score_bounds"] is None
    assert report["indices"]["physicochemical"]["negative_score"] is None


def test_position_context_and_site_evidence_are_scoped(risk):
    chemistry = "chemical_global_or_site"
    site = endpoint(
        chemistry,
        0.7,
        scope="site",
        site_id="A:N5",
        site={"chain_id": "A", "start": 5, "end": 5, "sequence": "N"},
    )
    report = risk.build_risk_report(case(endpoints=[site]))
    by_kind = {r["mechanism_or_axis"]: r for r in report["sequence_annotations"]}
    candidate = by_kind["asn_deamidation_context"]
    assert (candidate["start"], candidate["end"], candidate["context_sequence"]) == (
        5,
        5,
        "ACDENGKTL",
    )
    assert candidate["negative_score"] is None
    assert candidate["review_priority"] == -2
    observed = by_kind[site["endpoint_id"]]
    assert observed["negative_score"] == pytest.approx(-30)
    assert observed["native_value"] == pytest.approx(0.7)
    assert observed["native_unit"] == "fraction"
    assert observed["evidence"] == "Mapped measured endpoint"
    assert report["indices"]["physicochemical"]["negative_score"] is None
    assert report["indices"]["total"]["negative_score"] is None
    with pytest.raises(ValueError, match="site sequence differs"):
        risk.build_risk_report(case(endpoints=[{**site, "site": {**site["site"], "start": 4}}]))


def test_comparable_evidence_keeps_activity_and_structure_separate(risk):
    rows = [endpoint(axis, 0.9 - index / 10) for index, axis in enumerate(risk.AXES)]
    report = risk.build_risk_report(case(endpoints=rows))
    assert report["indices"]["function"]["negative_score"] == pytest.approx(-50)
    assert report["indices"]["physicochemical"]["negative_score"] == pytest.approx(-26.8)
    assert report["indices"]["total"]["negative_score"] == pytest.approx(-36.08)
    equal = risk.build_risk_report(case(endpoints=rows, weights=dict.fromkeys(risk.AXES, 0.2)))
    assert equal["indices"]["total"]["negative_score"] == pytest.approx(-30)
    different_exposure = [*rows[:-1], {**rows[-1], "condition_id": "another-condition"}]
    result = risk.build_risk_report(case(endpoints=different_exposure))
    assert result["indices"]["total"]["negative_score"] is None
    assert result["indices"]["physicochemical"]["negative_score"] == pytest.approx(-26.8)


@pytest.mark.parametrize(
    "field",
    ["source", "run_id", "source_batch_id", "sample_id", "control_id", "comparator_case_id"],
)
def test_total_does_not_mix_source_batches_or_control_material(risk, field):
    shared = {
        "source": "primary-study",
        "source_observation_id": "explicitly-registered-observation",
        "run_id": "run-1",
        "source_batch_id": "batch-1",
        "sample_id": "exposed-material",
        "control_id": "untreated-material",
        "comparator_case_id": "untreated-case",
    }
    rows = [endpoint(axis, 0.8, provenance={**shared}) for axis in risk.AXES]
    assert risk.build_risk_report(case(endpoints=rows))["indices"]["total"][
        "negative_score"
    ] == pytest.approx(-20)
    for variant in ("other-material", None):
        rows[-1]["provenance"][field] = variant
        indices = risk.build_risk_report(case(endpoints=rows))["indices"]
        assert indices["function"]["negative_score"] == pytest.approx(-20)
        assert indices["physicochemical"]["negative_score"] == pytest.approx(-20)
        assert indices["total"] == {"negative_score": None, "status": "mixed_source_context"}


def test_total_does_not_mix_readouts_with_different_recovery(risk):
    shared = {"source": "same-paper", "sample_id": "same-exposure-aliquots"}
    rows = [
        endpoint(
            axis,
            0.8,
            provenance={
                **shared,
                "readout_protocol": {"storage_after_neutralization_h": 0, "method": axis},
            },
        )
        for axis in risk.AXES
    ]
    assert risk.build_risk_report(case(endpoints=rows))["indices"]["total"][
        "negative_score"
    ] == pytest.approx(-20)
    rows[-1]["provenance"]["readout_protocol"]["storage_after_neutralization_h"] = 24
    indices = risk.build_risk_report(case(endpoints=rows))["indices"]
    assert indices["function"]["negative_score"] == pytest.approx(-20)
    assert indices["physicochemical"]["negative_score"] == pytest.approx(-20)
    assert indices["total"] == {"negative_score": None, "status": "mixed_recovery_context"}
    partial = risk.build_risk_report(case(endpoints=[rows[0], rows[-1]]))["indices"]["total"]
    assert "partial_score_bounds" not in partial


def test_partial_total_keeps_unmeasured_weight_and_exports_bounds(risk, tmp_path):
    endpoints = [endpoint(risk.FUNCTION_AXIS, 0.9)]
    report = risk.build_risk_report(case(endpoints=endpoints))
    total = report["indices"]["total"]
    bounds = total["partial_score_bounds"]
    assert total["negative_score"] is None and total.get("negative_score_bounds") is None
    assert report["indices"]["function"]["negative_score"] == pytest.approx(-10)
    assert bounds["lower"] == pytest.approx(-64)
    assert bounds["upper"] == pytest.approx(-4)
    assert bounds["lower_inclusive"] and bounds["upper_inclusive"]
    assert bounds["known_weight_fraction"] == pytest.approx(0.4)
    assert set(bounds["unresolved_axes"]) == set(risk.PHYSICOCHEMICAL)
    assert "partial_score_bounds" not in report["indices"]["physicochemical"]
    path = tmp_path / "risk.tsv"
    risk.write_table([report], path)
    with path.open() as stream:
        row = next(
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["mechanism_or_axis"] == "total"
        )
    assert row["negative_score"] == row["negative_score_lower"] == ""
    assert float(row["partial_score_lower"]) == pytest.approx(-64)
    assert float(row["partial_score_known_weight_fraction"]) == pytest.approx(0.4)
    assert set(json.loads(row["partial_score_components_json"])) == {risk.FUNCTION_AXIS}


def test_partial_total_weights_censor_and_excludes_local_endpoints(risk):
    weights = dict(zip(risk.AXES, (0.10, 0.20, 0.30, 0.25, 0.15), strict=True))
    function = endpoint(risk.FUNCTION_AXIS, 0.75)
    chain = endpoint(
        "physical_chain",
        None,
        unit="percent",
        observation_bounds={"upper": 5, "upper_inclusive": False},
    )
    local = endpoint(
        "physical_chain",
        0.2,
        endpoint_id="local",
        site={"chain_id": "A", "start": 4, "end": 5, "sequence": "EN"},
    )
    report = risk.build_risk_report(case(endpoints=[function, chain, local], weights=weights))
    total = report["indices"]["total"]["partial_score_bounds"]
    assert (total["lower"], total["upper"]) == pytest.approx((-88.75, -22.75))
    assert total["lower_inclusive"] and not total["upper_inclusive"]
    assert total["known_weight_fraction"] == pytest.approx(0.35)
    assert total["components"]["physical_chain"] == chain["endpoint_id"]
    shape = report["indices"]["physicochemical"]["partial_score_bounds"]
    assert shape["known_weight_fraction"] == pytest.approx(0.20 / 0.85)
    assert not shape["upper_inclusive"]


def test_partial_bounds_require_measured_unique_and_jointly_linked_components(risk):
    function = endpoint(risk.FUNCTION_AXIS, 1)
    chain = endpoint("physical_chain", 0.6)
    ambiguous = [function, chain, {**chain, "endpoint_id": "second-estimate"}]
    bounded = risk.build_risk_report(case(endpoints=ambiguous))["indices"]["total"]
    bounds = bounded["partial_score_bounds"]
    assert bounds["upper"] == 0
    assert bounds["unresolved_axes"]["physical_chain"] == "ambiguous_scored_endpoints"
    only_model = endpoint(risk.FUNCTION_AXIS, calibration_status="calibrated", model_id="frozen")
    unpaired = [
        {**row, "provenance": {"source": "shared-paper", "source_observation_id": str(index)}}
        for index, row in enumerate((function, chain))
    ]
    different_run = [
        {**row, "provenance": {**row["provenance"], "run_id": str(index)}}
        for index, row in enumerate((function, chain))
    ]
    for endpoints in ([only_model], unpaired, different_run):
        report = risk.build_risk_report(case(endpoints=endpoints))
        assert "partial_score_bounds" not in report["indices"]["total"]
    unrequested = risk.build_risk_report(case(endpoints=[function], include_total=False))
    assert "partial_score_bounds" not in unrequested["indices"]["total"]


def test_complete_measurements_still_require_a_shared_sample_or_run(risk):
    rows = [
        endpoint(axis, 0.8, provenance={"source": "one-paper", "source_observation_id": axis})
        for axis in risk.AXES
    ]
    total = risk.build_risk_report(case(endpoints=rows))["indices"]["total"]
    assert total == {"negative_score": None, "status": "unlinked_measurement_context"}
    for row in rows:
        row["provenance"]["run_id"] = "one-run"
    total = risk.build_risk_report(case(endpoints=rows))["indices"]["total"]
    assert total["negative_score"] == pytest.approx(-20)


def test_native_readouts_are_preserved_without_a_verified_score(risk, tmp_path):
    raw = endpoint(
        risk.FUNCTION_AXIS,
        125,
        unit="percent",
        measurement_kind="raw",
        calibration_status="not_assessed",
        uncertainty={"lower": 100, "upper": 130},
    )
    report = risk.build_risk_report(case(endpoints=[raw]))
    assert report["endpoints"][0]["prediction"] == 125
    assert report["indices"]["function"]["negative_score"] is None
    target = tmp_path / "risks.tsv"
    risk.write_table([report], target)
    with target.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    endpoint_row = next(r for r in rows if r["section"] == "endpoint")
    assert (endpoint_row["native_value"], endpoint_row["native_unit"]) == ("125", "percent")
    assert endpoint_row["native_uncertainty_upper"] == "130"
    assert endpoint_row["negative_score"] == ""


def test_measured_range_survives_scoring_and_tsv_without_a_midpoint(risk, tmp_path):
    bounded = endpoint(
        risk.FUNCTION_AXIS,
        None,
        unit="percent",
        observation_bounds={"lower": 17, "upper": 35, "upper_inclusive": False},
    )
    report = risk.build_risk_report(case(endpoints=[bounded]))
    function = report["indices"]["function"]
    assert function["status"] == "scored_interval"
    assert function["negative_score"] is None
    assert function["negative_score_bounds"]["lower"] == pytest.approx(-83)
    assert function["negative_score_bounds"]["upper"] == pytest.approx(-65)
    assert function["negative_score_bounds"]["upper_inclusive"] is False
    assert report["indices"]["total"]["negative_score"] is None
    path = tmp_path / "risks.tsv"
    risk.write_table([report], path)
    with path.open() as handle:
        observed = next(r for r in csv.DictReader(handle, delimiter="\t") if r["endpoint_id"])
    assert observed["native_value"] == ""
    assert observed["native_observation_lower"] == "17"
    assert observed["negative_score_upper_inclusive"] == "False"


def test_raw_censor_and_qualitative_site_preserve_only_native_evidence(risk):
    assay = endpoint(
        "physical_assembly",
        None,
        unit="percent",
        measurement_kind="raw",
        observation_bounds={"lower": 90, "lower_inclusive": False},
    )
    site = endpoint(
        "physical_chain",
        None,
        unit="qualitative",
        measurement_kind="raw",
        observation_text="fragment detected",
        site={"chain_id": "A", "start": 4, "end": 5, "sequence": "EN"},
        provenance={},
    )
    report = risk.build_risk_report(case(endpoints=[assay, site]))
    assert report["endpoints"][0]["status"] == "raw_observation_only"
    assert report["endpoints"][0]["observation_bounds"]["lower_inclusive"] is False
    assert report["endpoints"][0]["negative_score_bounds"] is None
    local = next(r for r in report["sequence_annotations"] if r.get("endpoint_id"))
    assert local["observation_text"] == "fragment detected"
    assert local["status"] == "measurement_provenance_missing"
    assert local["evidence"] != "Mapped measured endpoint"


def test_tsv_distinguishes_local_cleavage_bound_from_whole_chain_retention(risk, tmp_path):
    fragment = endpoint(
        "physical_chain",
        None,
        endpoint_id="fragment_detected",
        unit="percent",
        reference="degradation products",
        measurement_kind="raw",
        observation_bounds={"upper": 5, "upper_inclusive": False},
        site={"chain_id": "A", "start": 3, "end": 4, "sequence": "NH"},
    )
    parent = endpoint("physical_chain", 0.8, endpoint_id="intact_parent_retained")
    report = risk.build_risk_report(case(sequence="GQNHH", endpoints=[fragment, parent]))
    path = tmp_path / "risks.tsv"
    risk.write_table([report], path)
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    endpoints = {row["endpoint_id"]: row for row in rows if row["section"] == "endpoint"}
    local = endpoints["fragment_detected"]
    assert (local["chain_id"], local["start"], local["end"]) == ("A", "3", "4")
    assert local["context_sequence"] == "GQNHH"
    assert (local["scope"], local["measurement_kind"]) == ("endpoint", "raw")
    assert (local["native_observation_upper"], local["native_observation_upper_inclusive"]) == (
        "5",
        "False",
    )
    assert local["negative_score"] == local["negative_score_upper"] == ""
    whole = endpoints["intact_parent_retained"]
    assert whole["chain_id"] == whole["start"] == whole["end"] == ""
    assert (whole["scope"], whole["measurement_kind"]) == ("endpoint", "retained_fraction")
    assert float(whole["negative_score"]) == pytest.approx(-20)
    region = next(row for row in rows if row["section"] == "sequence_region")
    assert region["endpoint_id"] == local["endpoint_id"]
    assert region["scope"] == local["scope"]
    assert region["measurement_kind"] == local["measurement_kind"]


def test_joint_score_requires_a_common_control_and_compatible_exposure(risk):
    rows = [endpoint(axis) for axis in risk.AXES]
    alternate = [*rows[:-1], {**rows[-1], "reference": "different control"}]
    report = risk.build_risk_report(case(endpoints=alternate))
    assert report["indices"]["total"]["status"] == "mixed_reference"
    for index, row in enumerate(rows):
        row["provenance"]["exposure"] = {"buffer": "phosphate" if index == 4 else "borate"}
    report = risk.build_risk_report(case(endpoints=rows))
    assert {row["status"] for row in report["endpoints"]} == {"requires_matched_exposure"}
    request = case(endpoints=rows)
    request["conditions"]["buffer"] = "borate"
    report = risk.build_risk_report(request)
    assert all(row["status"] == "scored" for row in report["endpoints"][:-1])
    assert report["endpoints"][-1]["status"] == "requires_matched_exposure"
    rows[-1]["provenance"]["exposure"]["ph"] = 9
    report = risk.build_risk_report(case(endpoints=rows))
    assert report["endpoints"][-1]["status"] == "requires_matched_exposure"


def test_total_preserves_open_boundary_with_five_comparable_axes(risk):
    rows = [endpoint(axis, 1.0) for axis in risk.PHYSICOCHEMICAL]
    rows.append(
        endpoint(
            risk.FUNCTION_AXIS,
            None,
            observation_bounds={"upper": 0.2, "upper_inclusive": False},
        )
    )
    report = risk.build_risk_report(case(endpoints=rows))
    assert report["indices"]["physicochemical"]["negative_score"] == 0
    total = report["indices"]["total"]
    assert total["negative_score"] is None
    assert total["negative_score_bounds"] == {
        "lower": -40.0,
        "upper": -32.0,
        "lower_inclusive": True,
        "upper_inclusive": False,
    }


def test_measured_site_delta_has_its_own_negative_units_and_does_not_roll_up(risk):
    local = endpoint(
        risk.AXES[3],
        22,
        scope="site",
        site_id="A:N5",
        site={"chain_id": "A", "start": 5, "end": 5, "sequence": "N"},
        unit="percentage_points",
        measurement_kind="raw",
        site_damage_delta=True,
    )
    report = risk.build_risk_report(case(endpoints=[local]))
    annotation = next(r for r in report["sequence_annotations"] if r.get("endpoint_id"))
    assert annotation["negative_site_damage_pp"] == -22
    assert annotation["negative_score"] is None
    assert report["indices"]["total"]["negative_score"] is None
    low = risk.build_risk_report(case(endpoints=[{**local, "prediction": -0.6}]))
    assert low["endpoints"][0]["negative_site_damage_pp"] == 0
    unknown = risk.build_risk_report(case(endpoints=[{**local, "provenance": {}}]))
    assert unknown["endpoints"][0]["negative_site_damage_pp"] is None


def test_measured_site_damage_bounds_reverse_censoring_without_a_point(risk, tmp_path):
    local = endpoint(
        risk.AXES[3],
        None,
        scope="site",
        site_id="A:N5",
        site={"chain_id": "A", "start": 5, "end": 5, "sequence": "N"},
        unit="percentage_points",
        measurement_kind="raw",
        site_damage_delta=True,
        observation_bounds={"lower": 26.2, "upper": 27.2, "lower_inclusive": False},
    )
    report = risk.build_risk_report(case(endpoints=[local]))
    measured = report["endpoints"][0]
    assert measured["negative_site_damage_pp"] is None
    assert measured["negative_site_damage_pp_bounds"] == {
        "lower": -27.2,
        "upper": -26.2,
        "lower_inclusive": True,
        "upper_inclusive": False,
    }
    assert report["indices"]["total"]["negative_score"] is None
    table = tmp_path / "risk.tsv"
    risk.write_table([report], table)
    with table.open() as stream:
        mapped = next(
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["native_unit"] and row["section"] == "sequence_region"
        )
    assert mapped["negative_site_damage_pp_upper"] == "-26.2"
    assert mapped["negative_site_damage_pp_upper_inclusive"] == "False"
    no_excess = {**local, "observation_bounds": {"lower": -5, "upper": 0, "upper_inclusive": False}}
    clipped = risk.build_risk_report(case(endpoints=[no_excess]))["endpoints"][0]
    assert clipped["negative_site_damage_pp_bounds"] == {
        "lower": 0,
        "upper": 0,
        "lower_inclusive": True,
        "upper_inclusive": True,
    }


def test_fragment_localization_and_mass_stay_separate_from_chain_retention(risk, tmp_path):
    cut = endpoint(
        "physical_chain",
        1791,
        unit="Da",
        measurement_kind="raw",
        site_damage_delta=True,
        site={"chain_id": "A", "start": 2, "end": 3, "sequence": "DP"},
        provenance={"assay_id": "peptide_mass", "localization": "intact_fragment_mass_assignment"},
    )
    report = risk.build_risk_report(case(sequence="SDPTASVNCAKKIVSDGNGM", endpoints=[cut]))
    assert report["indices"]["physicochemical"]["negative_score"] is None
    table = tmp_path / "risk.tsv"
    risk.write_table([report], table)
    with table.open() as stream:
        localized = next(
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["section"] == "sequence_region" and row["native_value"]
        )
    assert localized["localization"] == "intact_fragment_mass_assignment"
    assert localized["site_localization_basis"] == "candidate_fragment_assignment"
    assert localized["evidence"] == "Candidate bond from fragment assignment"
    assert localized["native_value"] == "1791"
    assert not localized["negative_score"]


def test_gss_fragment_anchor_rejects_another_np_bond_on_the_same_chain(risk, tmp_path):
    sequence = (
        "MGSSHHHHHHSSGLVPRGSHMATNWGSLLQDKQQLEELARQAVDRALAEGVLLRTSQEPTSSEVVSYAPFTLFPSLVP"
        "SALLEQAYAVQMDFNLLVDAVSQNAAFLEQTLSSTIKQDDFTARLFDIHKQVLKEGIAQTVFLGLNRSDYMFQRSADG"
        "SPALKQIEINTISASFGGLASRTPAVHRHVLSVLSKTKEAGKILSNNPSKGLALGIAKAWELYGSPNALVLLIAQEKE"
        "RNIFDQRAIENELLARNIHVIRRTFEDISEKGSLDQDRRLFVDGQEIAVVYFRDGYMPRQYSLQNWEARLLLERSHAA"
        "KCPDIATQLAGTKKVQQELSRPGMLEMLLPGQPEAVARLRATFAGLYSLDVGEEGDQAIAEALAAPSRFVLKPQREGG"
        "GNNLYGEEMVQALKQLKDSEERASYILMEKIEPEPFENCLLRPGSPARVVQCISELGIFGVYVRQEKTLVMNKHVGHL"
        "LRTKAIEHADGGVAAGVAVLDNPYPV"
    )
    assert len(sequence) == 494 and sequence[202:204] == sequence[489:491] == "NP"
    case_id = "xu2025-gss-nbp1-50862-ph8-37c-48h"
    conditions = {
        "condition_id": case_id,
        "ph": 8.0,
        "temperature_c": 37,
        "duration_h": 48,
        "buffer": "sodium phosphate",
        "buffer_molar": 0.1,
    }
    fragment = endpoint(
        "physical_chain",
        0.137510907,
        endpoint_id="cyclic_fragment_to_parent_reporter_eic_ratio",
        condition_id=case_id,
        measurement_kind="raw",
        unit="percent",
        site={"chain_id": "A", "start": 490, "end": 491, "sequence": "NP"},
        provenance={
            "source_observation_id": "xu2025-gss-nbp1-50862-ph8-37c-48h-cyclic",
            "site_anchor": {
                "chain_id": "A",
                "peptide_start": 473,
                "peptide_sequence": "AIEHADGGVAAGVAVLDNPYPV",
                "site_start_in_peptide": 18,
                "site_end_in_peptide": 19,
            },
        },
    )
    open_fragment = {
        **fragment,
        "endpoint_id": "open_fragment_to_parent_reporter_eic_ratio",
        "prediction": 0.08454651,
        "provenance": {**fragment["provenance"], "source_observation_id": f"{case_id}-open"},
    }
    sample = case(case_id=case_id, sequence=sequence, conditions=conditions)
    sample["endpoints"] = [fragment, open_fragment]
    report = risk.build_risk_report(sample)
    for row, native in zip(report["endpoints"], (0.137510907, 0.08454651), strict=True):
        assert (row["site"]["start"], row["site"]["end"]) == (490, 491)
        assert row["prediction"] == native
        assert row["status"] == "raw_observation_only"
        assert row["site_localization_basis"] == "reporter_peptide"
        assert row["negative_score"] is None

    path = tmp_path / "gss.tsv"
    risk.write_table([report], path)
    with path.open() as stream:
        rows = [row for row in csv.DictReader(stream, delimiter="\t") if row["endpoint_id"]]
    assert {row["site_localization_basis"] for row in rows} == {"reporter_peptide"}
    assert {row["source_observation_id"] for row in rows} == {
        f"{case_id}-cyclic",
        f"{case_id}-open",
    }
    assert {row["evidence"] for row in rows if row["section"] == "sequence_region"} == {
        "Mapped measured endpoint"
    }

    misplaced = {**fragment, "site": {**fragment["site"], "start": 203, "end": 204}}
    with pytest.raises(ValueError, match="coordinates disagree with provenance.site_anchor"):
        risk.build_risk_report({**sample, "endpoints": [misplaced]})


def test_tsv_keeps_one_source_observation_id_for_multiple_candidate_bonds(risk, tmp_path):
    candidates = [
        endpoint(
            "physical_chain",
            1774,
            endpoint_id="fragment_mass",
            unit="Da",
            measurement_kind="raw",
            site={"chain_id": "A", "start": first, "end": last, "sequence": pair},
            provenance={
                "source": "https://doi.org/10.1007/s10529-015-2014-y",
                "source_observation_id": "gourbatsi-2016-s9-r5",
                "site_localization_basis": "candidate_fragment_assignment",
            },
        )
        for first, last, pair in ((1, 2, "SD"), (19, 20, "GM"))
    ]
    sequence = "SDPTASVNCAKKIVSDGNGM"
    source = case(case_id="gourbatsi-he16-model-f1-gourbatsi-2016-s9-r5", sequence=sequence)
    library = risk.evidence_references([{**source, "endpoints": candidates}])
    query = case(sequence=sequence, evidence_case_id=source["case_id"])
    (match,) = risk.evidence_lookup(query, library)["matching_source_reports"]
    report = match["source_report"]
    assert {row["site_localization_basis"] for row in report["endpoints"]} == {
        "candidate_fragment_assignment"
    }
    path = tmp_path / "risk.tsv"
    risk.write_table([report], path)
    with path.open() as stream:
        exported = [row for row in csv.DictReader(stream, delimiter="\t") if row["endpoint_id"]]
    assert {(row["section"], row["start"]) for row in exported} == {
        ("endpoint", "1"),
        ("endpoint", "19"),
        ("sequence_region", "1"),
        ("sequence_region", "19"),
    }
    assert {row["source_observation_id"] for row in exported} == {"gourbatsi-2016-s9-r5"}
    assert {row["site_localization_basis"] for row in exported} == {"candidate_fragment_assignment"}
    assert {row["native_value"] for row in exported} == {"1774"}
    assert {row["negative_score"] for row in exported} == {""}
    assert {row["evidence"] for row in exported if row["section"] == "sequence_region"} == {
        "Candidate bond from fragment assignment"
    }


@pytest.mark.parametrize(
    ("kind", "unit", "damage_delta", "prediction", "bounds"),
    [
        ("retained_fraction", "fraction", False, 0.7, None),
        ("retained_fraction", "fraction", False, None, {"lower": 0.5, "upper": 0.8}),
        ("raw", "percentage_points", True, 20, None),
        ("raw", "percentage_points", True, None, {"lower": 20, "upper": 30}),
    ],
)
def test_candidate_fragment_keeps_native_readings_and_leaves_local_scores_blank(
    risk, kind, unit, damage_delta, prediction, bounds
):
    entry = endpoint(
        "chemical_global_or_site",
        prediction,
        scope="site",
        site_id="A:D2-P3",
        site={"chain_id": "A", "start": 2, "end": 3, "sequence": "DP"},
        unit=unit,
        measurement_kind=kind,
        site_damage_delta=damage_delta,
        observation_bounds=bounds,
        provenance={
            "source_observation_id": "candidate-units-regression",
            "site_localization_basis": "candidate_fragment_assignment",
        },
    )
    report = risk.build_risk_report(case(sequence="SDPTASVNCAKKIVSDGNGM", endpoints=[entry]))
    (row,) = report["endpoints"]
    assert row["status"] == "raw_observation_only"
    assert row["prediction"] == prediction
    assert row["unit"] == unit
    if bounds is not None:
        assert {side: row["observation_bounds"][side] for side in bounds} == bounds
    (annotation,) = (
        item
        for item in report["sequence_annotations"]
        if item.get("endpoint_id") == row["endpoint_id"]
    )
    for item in (row, annotation):
        assert item["negative_score"] is None
        assert item["negative_score_bounds"] is None
        assert item["negative_site_damage_pp"] is None
        assert item["negative_site_damage_pp_bounds"] is None


def test_asn_pro_bond_review_uses_an_explicit_ammonia_exposure(risk):
    request = case(sequence="ATQNPTV")
    request["conditions"]["alkali"] = "NaOH"
    sodium = risk.build_risk_report(request)
    assert not sodium["sequence_annotations"]
    request["conditions"]["alkali"] = "ammonia"
    ammonia = risk.build_risk_report(request)
    bond = ammonia["sequence_annotations"][0]
    assert (bond["start"], bond["end"]) == (4, 5)
    assert bond["mechanism_or_axis"] == "asn_pro_ammonia_cleavage_context"
    assert bond["status"] == "sequence_review_only"
    assert bond["negative_score"] is None


def test_library_matches_full_literal_chains_and_exposure_without_transferring_scores(risk):
    context = {**case()["conditions"], "buffer": "phosphate", "buffer_molar": 0.1}
    chains = [
        {"chain_id": "HC", "sequence": "ACDENGKTLMRSVFY"},
        {"chain_id": "LC", "sequence": "ARNDSKVP"},
    ]
    source = case(case_id="registered-film", conditions=context, chains=chains)
    del source["sequence"]
    source["endpoints"] = [
        endpoint(risk.FUNCTION_AXIS, 0.78, provenance={"source": "study-a", "exposure": context})
    ]
    query = case(
        case_id="unseen-lot",
        conditions={**context, "condition_id": "query-exposure"},
        chains=[
            {"chain_id": "light", "sequence": "ARNDSKVP"},
            {"chain_id": "heavy", "sequence": "ACDENGKTLMRSVFY"},
        ],
    )
    del query["sequence"]
    result = risk.evidence_lookup(query, risk.evidence_references([source]))
    (found,) = result["matching_source_reports"]
    assert result["status"] == "matching_reported_conditions"
    assert found["source_chain_to_query_chain"] == {"HC": "heavy", "LC": "light"}
    assert found["source_report"]["indices"]["function"]["negative_score"] == pytest.approx(-22)
    assert risk.build_risk_report(query)["indices"]["function"]["negative_score"] is None
    assert not risk.evidence_lookup(
        {**query, "chains": query["chains"][:1]}, risk.evidence_references([source])
    )["matching_source_reports"]
    for conditions in (
        {k: v for k, v in context.items() if k != "buffer"},
        {**context, "ph": 10.0001},
        {**context, "buffer_molar": False},
    ):
        other = risk.evidence_lookup(
            {**query, "conditions": conditions}, risk.evidence_references([source])
        )
        assert other["status"] == "conditions_not_matched"
        assert not other["matching_source_reports"]

    explicit = {
        **query,
        "evidence_case_id": source["case_id"],
        "chains": [{**chain, "copy": 2} for chain in query["chains"]],
    }
    unknown_copies = risk.evidence_lookup(explicit, risk.evidence_references([source]))
    assert unknown_copies["status"] == "chain_copy_number_not_matched"
    assert not unknown_copies["matching_source_reports"]
    counted = {**source, "chains": [{**chain, "copy": 2} for chain in chains]}
    counted_refs = risk.evidence_references([counted])
    matched = risk.evidence_lookup(explicit, counted_refs)
    assert matched["matching_source_reports"][0]["source_chain_copy_numbers"] == {"HC": 2, "LC": 2}
    mismatch = {**explicit, "chains": [{**explicit["chains"][0], "copy": 1}, explicit["chains"][1]]}
    rejected = risk.evidence_lookup(mismatch, counted_refs)
    assert rejected["status"] == "chain_copy_number_not_matched"
    assert not rejected["available_source_contexts"]


def test_selecting_a_source_case_rejects_conflicting_exposure(risk):
    recorded = case(
        case_id="study-case",
        endpoints=[endpoint(risk.FUNCTION_AXIS, provenance={"source": "study-a"})],
    )
    references = risk.evidence_references([recorded])
    query = case(evidence_case_id="study-case", conditions={"ph": 10})
    result = risk.evidence_lookup(query, references)
    assert result["status"] == "source_case_selected"
    assert (
        result["matching_source_reports"][0]["source_report"]["conditions"]
        == recorded["conditions"]
    )
    result = risk.evidence_lookup({**query, "conditions": {"ph": 11}}, references)
    assert not result["matching_source_reports"]
    assert result["available_source_contexts"][0]["source_conditions"]["ph"] == 10


def test_unsequenced_material_preserves_raw_readouts_without_a_chain_match(risk):
    assembly = endpoint(
        "physical_assembly",
        61.5,
        unit="percent",
        reference="densitometry of recovered preparation",
        measurement_kind="raw",
        provenance={"source": "study-a"},
    )
    function = endpoint(
        risk.FUNCTION_AXIS,
        4550,
        unit="U/mg",
        reference="specific activity of recovered preparation",
        measurement_kind="raw",
        provenance={"source": "study-a"},
    )
    source = case(sequence_match_scope=risk.UNSEQUENCED_MATERIAL, endpoints=[assembly, function])
    del source["sequence"]
    report = risk.build_risk_report(source)
    assert report["sequence_support"] == "sequence_unavailable"
    assert report["sequence_annotations"] == []
    assert [entry["prediction"] for entry in report["endpoints"]] == [61.5, 4550]
    assert {entry["status"] for entry in report["endpoints"]} == {"raw_observation_only"}
    assert all(row["negative_score"] is None for row in report["indices"].values())
    assert risk.evidence_references([source]) == []
    assert risk.evidence_lookup(source, [])["status"] == "sequence_unavailable"
    with pytest.raises(ValueError, match="supports raw measured endpoints"):
        risk.build_risk_report(
            {**source, "endpoints": [{**function, "measurement_kind": "retained_fraction"}]}
        )


def test_protected_peptide_matches_same_termini_only(risk):
    exposure = {**case()["conditions"], "buffer": "phosphate"}
    source = case(
        case_id="protected",
        sequence="YADDFK",
        conditions={**exposure, "terminal_chemistry": "N-acetyl and C-amidated"},
        endpoints=[endpoint(risk.FUNCTION_AXIS, provenance={"source": "study-a"})],
    )
    references = risk.evidence_references([source])
    base = {"case_id": "query", "conditions": exposure}
    capped = {"chain_id": "peptide", "sequence": "YADDFK", "termini": {"n": "acetyl", "c": "amide"}}
    matched = risk.evidence_lookup({**base, "chains": [capped]}, references)
    assert matched["status"] == "matching_reported_conditions"
    assert matched["matching_source_reports"][0]["terminal_chemistry_status"] == "matched"
    free = {**capped, "termini": {"n": "free amine", "c": "free carboxylate"}}
    explicit_source = {**base, "evidence_case_id": source["case_id"]}
    rejected = risk.evidence_lookup({**explicit_source, "chains": [free]}, references)
    assert rejected["status"] == "chain_terminal_chemistry_not_matched"
    assert not rejected["matching_source_reports"]
    browsed = risk.evidence_lookup({**explicit_source, "sequence": "YADDFK"}, references)
    assert browsed["status"] == "source_case_selected"
    assert (
        browsed["matching_source_reports"][0]["terminal_chemistry_status"]
        == risk.UNCONFIRMED_TERMINI
    )
    with pytest.raises(ValueError, match="Conflicting chain and condition terminal chemistry"):
        risk.evidence_lookup(
            {**explicit_source, "conditions": source["conditions"], "chains": [free]}, references
        )


def test_library_tsv_keeps_assays_separate_and_deduplicates_repeated_queries(
    risk, tmp_path, monkeypatch
):
    context = {**case()["conditions"], "buffer": "borate"}
    library = [
        case(
            case_id=f"study-{name}",
            conditions=context,
            endpoints=[
                endpoint(
                    risk.FUNCTION_AXIS,
                    retained=value,
                    reference=control,
                    provenance={"source": name},
                )
            ],
        )
        for name, value, control in (("one", 0.78, "untreated"), ("two", 0.6, "start of stress"))
    ]
    source = tmp_path / "library.json"
    queries = tmp_path / "queries.json"
    output = tmp_path / "report.json"
    table = tmp_path / "report.tsv"
    source.write_text(json.dumps(library))
    queries.write_text(json.dumps([case(case_id=name, conditions=context) for name in ("a", "b")]))
    monkeypatch.setattr(
        "sys.argv",
        [
            "alkali_risk_score.py",
            str(queries),
            str(output),
            "--tsv",
            str(table),
            "--evidence-library",
            str(source),
        ],
    )
    risk.main()
    reports = json.loads(output.read_text())
    assert all(len(report["evidence_lookup"]["matching_source_reports"]) == 2 for report in reports)
    assert all(report["indices"]["function"]["negative_score"] is None for report in reports)
    with table.open() as stream:
        observed = [
            row for row in csv.DictReader(stream, delimiter="\t") if row["section"] == "endpoint"
        ]
    assert [(row["case_id"], row["reference"]) for row in observed] == [
        ("evidence:study-one", "untreated"),
        ("evidence:study-two", "start of stress"),
    ]


@pytest.mark.parametrize(
    ("chains", "expected_sites"),
    [
        (
            [{"chain_id": "A", "sequence": "ACDPNVKMLFESGKACDPNVK"}],
            [{"chain_id": "A", "start": 3, "end": 4}, {"chain_id": "A", "start": 17, "end": 18}],
        ),
        (
            [{"chain_id": "A", "sequence": "ACDPNVK"}, {"chain_id": "B", "sequence": "ACDPNVK"}],
            [{"chain_id": "A", "start": 3, "end": 4}, {"chain_id": "B", "start": 3, "end": 4}],
        ),
    ],
)
def test_repeated_reporter_peptide_keeps_raw_observation_and_candidates(
    risk, tmp_path, chains, expected_sites
):
    entry = endpoint(
        "chemical_global_or_site",
        2,
        scope="site",
        site_id="A:D3-P4",
        site={"chain_id": "A", "start": 3, "end": 4, "sequence": "DP"},
        measurement_kind="raw",
        unit="percentage_points",
        site_damage_delta=True,
        provenance={
            "source_observation_id": "repeat-reporter-assay",
            "site_anchor": {
                "chain_id": "A",
                "peptide_start": 1,
                "peptide_sequence": "ACDPNVK",
                "site_start_in_peptide": 3,
                "site_end_in_peptide": 4,
            },
        },
    )
    sample = case(chains=chains, endpoints=[entry])
    sample.pop("sequence")
    report = risk.build_risk_report(sample)
    (row,) = report["endpoints"]
    (annotation,) = report["sequence_annotations"]
    assert row["prediction"] == annotation["native_value"] == 2
    assert row["status"] == "raw_observation_only"
    for recorded in (row, annotation):
        assert recorded["site_localization_basis"] == "ambiguous_reporter_peptide"
        assert recorded["candidate_sites"] == expected_sites
        assert recorded["negative_score"] is None
        assert recorded["negative_site_damage_pp"] is None
    assert annotation["evidence"] == "Candidate coordinates from a nonunique reporter peptide"
    path = tmp_path / "ambiguous-reporter.tsv"
    risk.write_table([report], path)
    with path.open() as stream:
        exported = [row for row in csv.DictReader(stream, delimiter="\t") if row["endpoint_id"]]
    assert len(exported) == 2
    assert all(json.loads(row["candidate_sites_json"]) == expected_sites for row in exported)
    assert all(row["source_observation_id"] == "repeat-reporter-assay" for row in exported)
