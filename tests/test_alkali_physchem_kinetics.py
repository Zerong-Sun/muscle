"""Check exact-scope kinetic estimates and conservative event bounds."""

import math
from copy import deepcopy
from hashlib import sha256
from importlib import import_module
from pathlib import Path

import pytest

CHAINS = {"A": "ANNGAT"}
TERMINI = {"A": {"n": "free", "c": "amide"}}
COPIES = {"A": 1}
EXPOSURE = {"ph": 9.0, "temperature_c": 25, "buffer": "borate", "buffer_molar": 0.05}
RECOVERY = {"quench_ph": 7, "hold_h": 0}


@pytest.fixture
def kinetics(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    return import_module("alkali_physchem_kinetics")


@pytest.fixture
def scope():
    return {
        "construct_id": "synthetic-fixture-peptide",
        "molecular_form": "oxidized fixture; fully unmodified N sites",
        "conditions": {**EXPOSURE, "condition_id": "fixture", "duration_h": 2},
        "measurement_state": "after_neutralization",
        "recovery_protocol": deepcopy(RECOVERY),
    }


@pytest.fixture
def rate(kinetics, scope):
    return {
        "rate_id": "test-n2",
        "model": kinetics.KINETIC_MODEL,
        "reference": kinetics.REFERENCE,
        "endpoint": "chemical_site",
        "reaction": "deamidation",
        "site": {"chain_id": "A", "start": 2, "end": 2, "sequence": "N"},
        "construct": {
            "construct_id": scope["construct_id"],
            "molecular_form": scope["molecular_form"],
            "chains": {
                "A": {
                    "sequence_sha256": sha256(CHAINS["A"].encode()).hexdigest(),
                    "copy": 1,
                    "termini": deepcopy(TERMINI["A"]),
                }
            },
        },
        "exposure": deepcopy(EXPOSURE),
        "measurement_state": scope["measurement_state"],
        "recovery_protocol": deepcopy(RECOVERY),
        "time_range_h": [0, 3],
        "rate_per_h": -math.log(0.8) / 2,
        "source": {
            "url": "https://example.invalid/fixture-source",
            "locator": "synthetic test table 1",
            "quantity": kinetics.QUANTITY["chemical_site"],
        },
        "population_id": "same-chain-population",
    }


def run(kinetics, case, records, copies=COPIES, termini=TERMINI, chains=CHAINS):
    return kinetics.build_kinetics_report(chains, case, records, copies=copies, termini=termini)


def test_rate_replay_retains_units_scope_and_source(kinetics, scope, rate):
    scope["conditions"]["buffer_concentration_molar"] = scope["conditions"].pop("buffer_molar")
    result = run(kinetics, scope, [rate])
    assert result["status"] == "conditioned_kinetic_estimates"
    assert result["excluded"] == []
    (row,) = result["matched"]
    assert row["endpoint"] == "chemical_site"
    assert row["site"] == rate["site"]
    assert row["source"] == rate["source"]
    assert row["negative_score"] == pytest.approx(-20)
    assert row["retained_fraction"] == pytest.approx(0.8)
    assert result["enumerated_event_bounds"] == []


def test_opposite_rate_endpoints_and_dependence_free_bounds(kinetics, scope, rate):
    second = deepcopy(rate)
    second["rate_id"] = "test-n3"
    second["site"].update(start=3, end=3)
    second.pop("rate_per_h")
    # Between 10% and 30% modified at t = 2 h.
    second["rate_bounds_per_h"] = [-math.log(0.9) / 2, -math.log(0.7) / 2]
    result = run(kinetics, scope, [rate, second])
    low, high = result["matched"][1]["retained_fraction_bounds"].values()
    assert (low, high) == pytest.approx((0.7, 0.9))
    low, high = result["matched"][1]["negative_score_bounds"].values()
    assert (low, high) == pytest.approx((-30, -10))
    (bound,) = result["enumerated_event_bounds"]
    assert bound["scope"] == "enumerated_events_on_same_chain_population"
    low, high = bound["none_of_these_events_fraction_bounds"].values()
    assert (low, high) == pytest.approx((0.5, 0.8))
    second["site"].update(start=2, end=2)
    (bound,) = run(kinetics, scope, [rate, second])["enumerated_event_bounds"]
    assert bound["status"] == "ambiguous_duplicate_event_sites"
    assert "none_of_these_events_fraction_bounds" not in bound
    for changes in (
        {"population_id": "independent-sample"},
        {
            "endpoint": "scissile_bond",
            "site": {"chain_id": "A", "start": 2, "end": 3, "sequence": "NN"},
            "source": {**rate["source"], "quantity": kinetics.QUANTITY["scissile_bond"]},
        },
    ):
        assert run(kinetics, scope, [rate, {**second, **changes}])["enumerated_event_bounds"] == []


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"ph": 9.01}, "exposure_mismatch_or_incomplete"),
        ({"ionic_strength_molar": 0.10}, "exposure_mismatch_or_incomplete"),
        ({"buffer_molar": None}, "exposure_mismatch_or_incomplete"),
        ({"duration_h": 4}, "outside_source_time_range"),
        ({"cycles": 2}, "non_single_exposure_protocol"),
    ],
)
def test_query_conditions_are_exact(kinetics, scope, rate, change, reason):
    scope["conditions"].update(change)
    result = run(kinetics, scope, [rate])
    assert result["matched"] == []
    assert result["excluded"] == [{"rate_id": rate["rate_id"], "reason": reason}]


def test_query_identity_and_recovery_are_exact(kinetics, scope, rate):
    def reason(case, **metadata):
        return run(kinetics, case, [rate], **metadata)["excluded"][0]["reason"]

    assert reason(scope, copies={}) == "query_construct_identity_incomplete"
    assert reason(scope, termini={"A": {"n": "free"}}) == "query_construct_identity_incomplete"
    assert reason(scope, chains={"A": "ANXGAT"}) == "query_construct_identity_incomplete"
    assert reason(scope, copies={"A": 2}) == "construct_identity_mismatch"
    assert reason(scope, chains={"A": "ANNGAW"}) == "construct_identity_mismatch"
    assert reason({**scope, "molecular_form": "reduced"}) == "construct_identity_mismatch"
    assert reason({**scope, "recovery_protocol": {"quench_ph": 7, "hold_h": 3}}) == (
        "measurement_state_or_recovery_mismatch"
    )
    assert reason({**scope, "measurement_state": None}) == "measurement_state_or_recovery_mismatch"


def test_source_quantities_are_preserved_and_reversible_rates_excluded(kinetics, scope, rate):
    assert run(kinetics, scope, [])["status"] == "no_rate_records_supplied"
    reversible = {**rate, "model": "reversible_first_order"}
    assert run(kinetics, scope, [reversible])["excluded"][0]["reason"] == (
        "unsupported_model_or_initial_reference"
    )
    invalid = {**rate, "source": {**rate["source"], "quantity": "chromatographic_peak_area"}}
    with pytest.raises(ValueError, match="matching measured quantity"):
        run(kinetics, scope, [invalid])
    intact = {
        **rate,
        "endpoint": "intact_construct",
        "reaction": "loss of recovered full-length chain",
        "source": {**rate["source"], "quantity": kinetics.QUANTITY["intact_construct"]},
    }
    with pytest.raises(ValueError, match="cannot have a localized site"):
        run(kinetics, scope, [intact])
    intact.pop("site")
    (row,) = run(kinetics, scope, [intact])["matched"]
    assert row["endpoint"] == "intact_construct"
    assert row["site"] is None
    assert row["retained_fraction"] == pytest.approx(0.8)


@pytest.mark.parametrize("ref_scope", ["reference_only", "unsequenced_material"])
def test_reference_sequence_can_never_match_exact_kinetics(kinetics, scope, rate, ref_scope):
    result = run(kinetics, {**scope, "sequence_match_scope": ref_scope}, [rate])
    assert result["matched"] == []
    assert result["excluded"] == [
        {"rate_id": rate["rate_id"], "reason": "query_sequence_not_exact_assayed_construct"}
    ]


def test_nested_explicit_recovery_is_resolved_and_checked(kinetics, scope, rate):
    scope["readout_protocol"] = {
        "measurement_state": scope.pop("measurement_state"),
        "recovery_protocol": scope.pop("recovery_protocol"),
        "assay_name": "some assay label",
    }
    result = run(kinetics, scope, [rate])
    assert result["matched"]
    assert result["readout"] == {
        "measurement_state": "after_neutralization",
        "recovery_protocol": RECOVERY,
    }
    mismatched = {
        **scope,
        "readout_protocol": {**scope["readout_protocol"], "recovery_protocol": {"hold_h": 1}},
    }
    assert run(kinetics, mismatched, [rate])["excluded"][0]["reason"] == (
        "measurement_state_or_recovery_mismatch"
    )
    conflicting = {**scope, "measurement_state": "during_exposure"}
    with pytest.raises(ValueError, match="Conflicting kinetics field measurement_state"):
        run(kinetics, conflicting, [rate])
    conflicting = {
        **scope,
        "conditions": {**scope["conditions"], "recovery_protocol": {"hold_h": 1}},
    }
    with pytest.raises(ValueError, match="Conflicting kinetics field recovery_protocol"):
        run(kinetics, conflicting, [rate])


def test_recovery_cannot_be_unspecified_or_contradict_in_situ_measurement(kinetics, scope, rate):
    for state in ("post_exposure_recovery_unspecified", "during_exposure"):
        invalid = {**rate, "measurement_state": state}
        with pytest.raises(ValueError, match="explicit exposure and recovery/readout metadata"):
            run(kinetics, scope, [invalid])
    during_exposure = {"measurement_state": "during_exposure", "recovery_protocol": {}}
    result = run(kinetics, {**scope, **during_exposure}, [{**rate, **during_exposure}])
    assert result["status"] == "conditioned_kinetic_estimates"


@pytest.mark.parametrize(
    "context", [{"hold_h": None}, {"hold_h": math.inf}, {"details": {}}, {"hold_h": "not_reported"}]
)
def test_unknown_or_nonfinite_protocol_cannot_look_exact(kinetics, scope, rate, context):
    with pytest.raises(ValueError, match="explicit exposure and recovery/readout metadata"):
        run(
            kinetics,
            {**scope, "recovery_protocol": context},
            [{**rate, "recovery_protocol": context}],
        )


def test_large_integer_dose_and_underflowed_closed_bounds_are_safe(kinetics, scope, rate):
    large = 10**300
    scope["conditions"]["duration_h"] = large
    huge = {**rate, "rate_per_h": large, "time_range_h": [0, large]}
    (row,) = run(kinetics, scope, [huge])["matched"]
    assert (row["retained_fraction"], row["negative_score"]) == (0, -100)
    huge.pop("rate_per_h")
    huge["rate_bounds_per_h"] = [large, large]
    (row,) = run(kinetics, scope, [huge])["matched"]
    assert row["retained_fraction_bounds"] == {"lower": 0, "upper": math.ulp(0.0)}
    assert row["negative_score_bounds"]["lower"] == -100


def test_tiny_scores_and_joint_closure_are_numerically_preserved(kinetics, scope, rate):
    scope["conditions"]["duration_h"] = 0.5
    trace = {**rate, "rate_per_h": math.ulp(0.0)}
    (row,) = run(kinetics, scope, [trace])["matched"]
    assert row["negative_score"] < 0
    assert row["event_probability_bounds"]["upper"] > 0

    scope["conditions"]["duration_h"] = 1
    weak = {**rate, "rate_per_h": 1e-20}
    strong = {
        **rate,
        "rate_id": "test-n3",
        "site": {**rate["site"], "start": 3, "end": 3},
        "rate_per_h": 42,
    }
    (bound,) = run(kinetics, scope, [weak, strong])["enumerated_event_bounds"]
    joint = bound["none_of_these_events_fraction_bounds"]
    assert joint["lower"] > 0
    assert joint["lower"] <= math.exp(-42) + math.expm1(-1e-20)
    assert joint["upper"] >= math.exp(-42)
    no_events = [{**r, "rate_per_h": 0} for r in (weak, strong)]
    (bound,) = run(kinetics, scope, no_events)["enumerated_event_bounds"]
    assert bound["none_of_these_events_fraction_bounds"] == {"lower": 1.0, "upper": 1.0}


def test_repeated_equivalent_events_deduplicate_but_conflicts_are_visible(kinetics, scope, rate):
    duplicate = {
        **rate,
        "rate_id": "same-event",
        "rate_per_h": None,
        "rate_bounds_per_h": [rate["rate_per_h"], rate["rate_per_h"]],
    }
    second = {**rate, "rate_id": "test-n3", "site": {**rate["site"], "start": 3, "end": 3}}
    baseline = run(kinetics, scope, [rate, second])["enumerated_event_bounds"][0]
    (bound,) = run(kinetics, scope, [rate, duplicate, second])["enumerated_event_bounds"]
    assert bound["rate_ids"] == ["test-n2", "same-event", "test-n3"]
    assert (
        bound["none_of_these_events_fraction_bounds"]
        == baseline["none_of_these_events_fraction_bounds"]
    )
    (bound,) = run(
        kinetics, scope, [rate, {**duplicate, "reaction": "alternate mechanism"}, second]
    )["enumerated_event_bounds"]
    assert bound["status"] == "ambiguous_duplicate_event_sites"


def signal_rate(kinetics, rate):
    return {
        **rate,
        "rate_id": "test-fitted-n2-signal",
        "reference": kinetics.SIGNAL_REFERENCE,
        "source": {**rate["source"], "quantity": kinetics.SIGNAL_QUANTITY},
    }


def test_fitted_parent_signal_replay_has_no_retention_or_joint_event_score(kinetics, scope, rate):
    signal = signal_rate(kinetics, rate)
    result = run(kinetics, scope, [signal])
    assert result["status"] == "conditioned_parent_signal_estimates"
    (row,) = result["matched"]
    assert row["status"] == "conditioned_parent_signal_estimate"
    assert row["signal_fraction"] == pytest.approx(0.8)
    assert row["signal_fraction_bounds"] is None
    assert all(
        row[key] is None
        for key in (
            "retained_fraction",
            "retained_fraction_bounds",
            "negative_score",
            "negative_score_bounds",
            "event_probability_bounds",
        )
    )
    other_site = {**rate, "site": {**rate["site"], "start": 3, "end": 3}}
    mixed = run(kinetics, scope, [signal, other_site])
    assert mixed["status"] == "conditioned_kinetic_estimates"
    assert mixed["enumerated_event_bounds"] == []
    assert mixed["matched"][1]["retained_fraction"] == pytest.approx(0.8)


def test_fitted_parent_signal_bounds_preserve_exact_scope(kinetics, scope, rate):
    signal = signal_rate(kinetics, rate)
    signal.pop("rate_per_h")
    signal["rate_bounds_per_h"] = [-math.log(0.9) / 2, -math.log(0.7) / 2]
    (row,) = run(kinetics, scope, [signal])["matched"]
    assert row["signal_fraction"] is None
    assert row["signal_fraction_bounds"] == pytest.approx({"lower": 0.7, "upper": 0.9})
    wrong_conditions = {**scope, "conditions": {**scope["conditions"], "ph": 9.5}}
    assert run(kinetics, wrong_conditions, [signal])["excluded"][0]["reason"] == (
        "exposure_mismatch_or_incomplete"
    )
    with pytest.raises(ValueError, match="supports chemical_site only"):
        run(kinetics, scope, [{**signal, "endpoint": "intact_construct", "site": None}])
