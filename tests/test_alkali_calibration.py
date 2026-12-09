"""Exercise grouped calibration and final coverage through the real prospective audit."""

import csv
import json
from hashlib import sha256
from importlib import import_module
from pathlib import Path

import pytest

TASK = "enzyme_residual_activity_after_alkali"
UNIT = "percent"
PROTOCOL = "fixture family sampling and common assay procedure"
CAL_MEASURED = "2025-01-04T12:00:00Z"
FINAL_MEASURED = "2025-01-07T12:00:00Z"


def fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path, payload):
    path.write_text(json.dumps(payload, allow_nan=False) + "\n", encoding="utf-8")
    return path


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        out = csv.DictWriter(handle, fields, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    return path


def fixture_sequence(reference):
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    return "".join(alphabet[i % len(alphabet)] for i in sha256(reference.encode()).digest())


def cohort_case(prefix, ordinal):
    key = f"{prefix}-{ordinal}"
    reference = f"fixture-family-evidence-{key}"
    return {
        "case_id": f"case-{key}",
        "condition_id": f"condition-{key}",
        "task_id": TASK,
        "unit": UNIT,
        "family_id": f"family-{key}",
        "parent_id": f"parent-{key}",
        "sequence_sha256": sha256(fixture_sequence(reference).encode("ascii")).hexdigest(),
        "family_evidence": reference,
        "independent_group_id": f"group-{key}",
    }


def after_outcome(label_kind="point", **fields):
    return {"outcome_status": "measured", "label_kind": label_kind, **fields}


@pytest.fixture
def setup_audited_inputs(tmp_path, monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
    monkeypatch.syspath_prepend(str(scripts))
    audit_module = import_module("audit_prospective")
    calibration = import_module("mac_training_calibration")
    snapshot = tmp_path / "snapshot"
    snapshot.mkdir()
    manifest = write_json(snapshot / "manifest.json", {"test_only": True})
    empty_snapshot = {"observations": [], "chains": []}
    monkeypatch.setattr(audit_module, "verify", lambda path: empty_snapshot)
    snapshot_sha = fingerprint(manifest)
    lock_root = tmp_path / "model-lock"
    lock_root.mkdir()
    model = write_json(
        lock_root / "M1.json",
        {
            "model": "M1",
            "task_id": TASK,
            "unit": UNIT,
            "development_manifest_sha256": snapshot_sha,
        },
    )
    model_sha = fingerprint(model)
    lock = write_json(
        lock_root / "lock_manifest.json",
        {
            "development_manifest_sha256": snapshot_sha,
            "models": {"M1": {"model_sha256": model_sha}},
        },
    )

    def plan(
        name,
        role,
        rows,
        *,
        overrides=None,
        registration_overrides=None,
        radius_report=None,
        bind_inputs=True,
        input_values=None,
        prediction_values=None,
    ):
        folder = tmp_path / name
        folder.mkdir()
        cohort = write_csv(
            folder / "cohort.csv", (*audit_module.COHORT_FIELDS, "independent_group_id"), rows
        )
        predictions = write_csv(
            folder / "predictions.csv",
            (*audit_module.CASE_FIELDS, "prediction"),
            [
                {key: row[key] for key in audit_module.CASE_FIELDS}
                | {"prediction": (prediction_values or {}).get(row["case_id"], 80)}
                for row in rows
            ],
        )
        final = role == "final_test"
        registration = {
            "reservation_mode": "post_freeze_prospective",
            "validation_role": role,
            "group_sampling_protocol": PROTOCOL,
            "independent_group_review_reference": "fixture-group-independence-review",
            "development_manifest_sha256": snapshot_sha,
            "model_sha256": model_sha,
            "model_frozen_at": "2025-01-01T12:00:00Z",
            "reserved_at": "2025-01-05T12:00:00Z" if final else "2025-01-02T12:00:00Z",
            "prediction_registered_at": "2025-01-06T12:00:00Z" if final else "2025-01-03T12:00:00Z",
            "reservation_reference": f"fixture-{name}-reservation",
            "prediction_receipt_reference": f"fixture-{name}-receipt",
            "homology_review_reference": "fixture-public-reference-review",
            "cohort_sha256": fingerprint(cohort),
            "prediction_sha256": fingerprint(predictions),
        }
        if bind_inputs:
            case_fields = dict.fromkeys(audit_module.PREDICTION_CASE_FIELDS)
            for options in (input_values or {}).values():
                case_fields.update(dict.fromkeys(options))
            cases = write_csv(
                folder / "cases.csv",
                tuple(case_fields),
                [
                    {
                        **{field: row[field] for field in audit_module.CASE_FIELDS},
                        "construct_id": row["sequence_sha256"],
                        "exposure_ph": 10,
                        "exposure_temperature_c": 30,
                        "exposure_duration_h": 1,
                        "denominator": "same_construct_untreated",
                        **(input_values or {}).get(row["case_id"], {}),
                    }
                    for row in rows
                ],
            )
            sequences = {
                row["sequence_sha256"]: fixture_sequence(row["family_evidence"]) for row in rows
            }
            chains = write_csv(
                folder / "chains.csv",
                audit_module.CHAIN_FIELDS,
                [
                    {
                        "construct_id": key,
                        "sequence_sha256": key,
                        "sequence": sequence,
                        "chain_role": "assayed_enzyme",
                        "copy_number": 1,
                    }
                    for key, sequence in sequences.items()
                ],
            )
            receipt = write_json(
                folder / audit_module.INPUT_RECEIPT,
                {
                    "schema_version": 1,
                    "model_sha256": model_sha,
                    "model_lock_manifest_sha256": fingerprint(lock),
                    "cases_sha256": fingerprint(cases),
                    "chains_sha256": fingerprint(chains),
                    "prediction_sha256": fingerprint(predictions),
                },
            )
            registration["prediction_input_receipt_sha256"] = fingerprint(receipt)
        if radius_report:
            registration["calibration_sha256"] = fingerprint(radius_report)
        registration_path = write_json(
            folder / "registration.json", registration | (registration_overrides or {})
        )
        results = []
        for i, case in enumerate(rows):
            outcome = (overrides or {}).get(i, after_outcome(value=90))
            if outcome is None:
                continue
            default_time = FINAL_MEASURED if final else CAL_MEASURED
            results.append(
                {field: case[field] for field in audit_module.CASE_FIELDS}
                | {"source_ref": f"fixture-observation-{i}"}
                | ({"measured_at": default_time} if outcome["outcome_status"] == "measured" else {})
                | outcome
            )
        results_path = write_csv(
            folder / "results.csv", (*audit_module.RESULT_FIELDS, "qualitative_outcome"), results
        )
        write_json(
            folder / "results_manifest.json",
            {
                "registration_sha256": fingerprint(registration_path),
                "results_sha256": fingerprint(results_path),
            },
        )
        return folder

    return calibration, snapshot, model, plan


def test_group_max_uses_worst_bounded_interval_endpoint(setup_audited_inputs):
    module, snapshot, model, plan = setup_audited_inputs
    rows = [cohort_case("c", i) for i in range(9)]
    rows.append(dict(rows[0], case_id="case-c-replicate", condition_id="condition-c-replicate"))
    calibration_plan = plan(
        "cal",
        "calibration",
        rows,
        overrides={9: after_outcome("interval", lower=75, upper=123)},
    )
    result = module.calibrate(snapshot, calibration_plan, model)
    assert result["status"] == "calibrated"
    assert result["independent_groups"] == 9
    assert result["order_statistic"] == 9
    assert result["radius_pp"] == 43


def test_eight_groups_cannot_supply_ninety_percent_rank(setup_audited_inputs):
    module, snapshot, model, plan = setup_audited_inputs
    calibration_plan = plan("cal", "calibration", [cohort_case("c", i) for i in range(8)])
    result = module.calibrate(snapshot, calibration_plan, model)
    assert result["status"] == "calibration_insufficient_groups"
    assert result["independent_groups"] == 8
    assert result["order_statistic"] == 9
    assert result["radius_pp"] is None


def test_legacy_batch_remains_auditable_but_cannot_calibrate(setup_audited_inputs):
    module, snapshot, model, plan = setup_audited_inputs
    batch = plan("cal", "calibration", [cohort_case("c", i) for i in range(9)], bind_inputs=False)
    audit = module.audit(snapshot, batch, model)
    assert audit["status"] == "consistency_checks_passed"
    assert audit["prediction_input_binding_status"] == "unverified_legacy"
    with pytest.raises(ValueError, match="require a verified prediction input receipt"):
        module.calibrate(snapshot, batch, model)


@pytest.mark.parametrize(
    ("n", "status", "radius"),
    [
        (9, "calibration_unbounded_rank", None),
        (19, "calibrated", 10),
    ],
)
def test_one_sided_score_is_retained_in_group_order(setup_audited_inputs, n, status, radius):
    module, snapshot, model, plan = setup_audited_inputs
    calibration_plan = plan(
        "cal",
        "calibration",
        [cohort_case("c", i) for i in range(n)],
        overrides={0: after_outcome("right_censored", lower=90)},
    )
    result = module.calibrate(snapshot, calibration_plan, model)
    assert result["status"] == status
    assert result["independent_groups"] == n
    assert result["radius_pp"] == radius


@pytest.mark.parametrize(
    "bad_outcome",
    [
        None,
        {"outcome_status": "failed"},
        {"outcome_status": "not_measured"},
        after_outcome("qualitative", qualitative_outcome="fixture qualitative evidence"),
    ],
)
def test_incomplete_calibration_cannot_fit(setup_audited_inputs, bad_outcome):
    module, snapshot, model, plan = setup_audited_inputs
    calibration_plan = plan(
        "cal",
        "calibration",
        [cohort_case("c", i) for i in range(9)],
        overrides={0: bad_outcome},
    )
    result = module.calibrate(snapshot, calibration_plan, model)
    assert result["status"] == "calibration_incomplete_outcomes"
    assert result["radius_pp"] is None


@pytest.fixture
def calibrated_pair(tmp_path, setup_audited_inputs):
    module, snapshot, model, plan = setup_audited_inputs
    rows = [cohort_case("c", i) for i in range(9)]
    calibration_plan = plan("cal", "calibration", rows)
    interval = module.calibrate(snapshot, calibration_plan, model)
    report = write_json(tmp_path / "calibration.json", interval)
    return module, snapshot, model, plan, rows, calibration_plan, report


def test_final_distinguishes_containment_miss_and_partial_overlap(calibrated_pair):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    final_plan = plan(
        "final",
        "final_test",
        [cohort_case("f", i) for i in range(3)],
        radius_report=report,
        overrides={
            0: after_outcome("interval", lower=70, upper=90),
            1: after_outcome("left_censored", upper=65),
            2: after_outcome("interval", lower=88, upper=95),
        },
    )
    assert module.evaluate(snapshot, calibration_plan, report, final_plan, model)[
        "coverage_counts"
    ] == {
        "confirmed_covered": 1,
        "confirmed_miss": 1,
        "indeterminate": 1,
    }


def test_legacy_final_batch_cannot_issue_coverage(calibrated_pair):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    final_plan = plan(
        "final",
        "final_test",
        [cohort_case("f", i) for i in range(3)],
        radius_report=report,
        bind_inputs=False,
    )
    audit = module.audit(snapshot, final_plan, model)
    assert audit["status"] == "consistency_checks_passed"
    assert audit["prediction_input_binding_status"] == "unverified_legacy"
    with pytest.raises(ValueError, match="require a verified prediction input receipt"):
        module.evaluate(snapshot, calibration_plan, report, final_plan, model)


def profile_cases(prefix, groups, grid):
    rows = []
    inputs = {}
    for i in range(groups):
        group = cohort_case(prefix, i)
        for ph in grid:
            row = {
                **group,
                "case_id": f"{group['case_id']}-ph{ph:g}",
                "condition_id": f"{group['condition_id']}-ph{ph:g}",
            }
            rows.append(row)
            inputs[row["case_id"]] = {
                "exposure_ph": ph,
                "exposure_metadata_json": json.dumps({"buffer": "glycine", "buffer_molar": 0.05}),
                "readout_protocol_json": json.dumps({"substrate": "xylan", "assay_ph": 8}),
            }
    return rows, inputs


@pytest.fixture
def calibrated_profiles(tmp_path, setup_audited_inputs):
    module, snapshot, model, plan = setup_audited_inputs
    grid = [9.0, 10.0]
    rows, inputs = profile_cases("c", 9, grid)
    prior = plan(
        "cal",
        "calibration",
        rows,
        input_values=inputs,
        registration_overrides={"ph_profile_grid": grid},
    )
    issued = write_json(tmp_path / "calibration.json", module.calibrate(snapshot, prior, model))
    return module, snapshot, model, plan, prior, issued, grid


@pytest.mark.parametrize("measured", [False, True])
def test_registered_ph_profile_keeps_thresholds_separate_from_final_coverage(
    calibrated_profiles, measured
):
    module, snapshot, model, plan, prior, issued, grid = calibrated_profiles
    rows, inputs = profile_cases("f", 3, grid)
    predictions = {
        case: (95 if values["exposure_ph"] == grid[0] else 60) for case, values in inputs.items()
    }
    final = plan(
        "final",
        "final_test",
        rows,
        input_values=inputs,
        prediction_values=predictions,
        radius_report=issued,
        registration_overrides={
            "ph_profile_grid": grid,
            "ph_profile_thresholds_percent": [50, 80] if measured else [50],
        },
        overrides=None if measured else dict.fromkeys(range(len(rows))),
    )
    report = module.registered_ph_profiles(snapshot, prior, issued, final, model, 80)
    assert report["coverage_status"] == ("evaluated" if measured else "final_outcomes_pending")
    assert report["empirical_group_coverage_bounds"] == ([0.0, 0.0] if measured else None)
    summary = report["threshold_validation_summary"]
    assert summary["activity_threshold_percent"] == 80
    assert summary["threshold_registration_status"] == (
        "pre_registered" if measured else "exploratory"
    )
    assert summary["independent_groups"] == 3
    assert summary["groups_with_all_measured_grid_points_decidable"] == (3 if measured else 0)
    assert summary["groups_with_exact_grid_agreement"] == 0
    assert summary["adjacent_transition_counts"] == (
        {"false_crossing": 3} if measured else {"unadjudicated": 3}
    )
    assert len(report["profiles"]) == 3
    for profile in report["profiles"]:
        assert profile["threshold"]["status"] == "calibrated_grid_only"
        assert profile["threshold"]["brackets_ph"] == [[9.0, 10.0]]
        assert profile["threshold_validation"]["exact_grid_agreement"] is (
            False if measured else None
        )


@pytest.mark.parametrize(
    ("forecast", "measurements", "expected"),
    (
        (
            ["meets", "below"],
            [after_outcome("right_censored", lower=80), after_outcome("left_censored", upper=79)],
            "matched_crossing",
        ),
        (
            ["meets", "below"],
            [after_outcome(value=79), after_outcome(value=80)],
            "reversed_crossing",
        ),
        (
            ["meets", "meets"],
            [after_outcome(value=90), after_outcome("interval", lower=69, upper=79)],
            "missed_crossing",
        ),
        (
            ["indeterminate", "below"],
            [after_outcome(value=90), after_outcome(value=70)],
            "withheld_at_crossing",
        ),
        (
            ["meets", "meets"],
            [after_outcome(value=75), after_outcome(value=70)],
            "opposite_stable_side",
        ),
        (
            ["meets", "below"],
            [after_outcome(value=90), after_outcome("left_censored", upper=80)],
            "unadjudicated",
        ),
    ),
)
def test_threshold_direction_and_censoring(setup_audited_inputs, forecast, measurements, expected):
    module, *_ = setup_audited_inputs
    points = [{"ph": ph, "case_id": str(ph)} for ph in (9, 10)]
    outcomes = {
        str(point["ph"]): {"lower": "", "upper": "", **measurement, "source_ref": "fixture"}
        for point, measurement in zip(points, measurements, strict=True)
    }
    result = module.validate_threshold(points, forecast, outcomes, 80)
    (edge,) = result["adjacent_transitions"]
    assert edge["agreement"] == expected
    if expected == "matched_crossing":
        assert edge["predicted_transition"] == edge["measured_transition"] == "down"
        assert result["grid"][0]["observed_bounds_pp"] == [80, None]
        assert result["grid"][1]["observed_bounds_pp"] == [None, 79]
    if expected == "reversed_crossing":
        assert edge["predicted_transition"] == "down"
        assert edge["measured_transition"] == "up"


def test_zero_measurement_bounds_remain_closed(setup_audited_inputs):
    module, *_ = setup_audited_inputs
    points = [{"ph": ph, "case_id": str(ph)} for ph in (9, 10)]
    outcomes = {
        "9": {"lower": "", "upper": 0, **after_outcome("left_censored"), "source_ref": "fixture"},
        "10": {"lower": 0, "upper": 0, **after_outcome("interval"), "source_ref": "fixture"},
    }
    result = module.validate_threshold(points, ["below", "below"], outcomes, 50)
    assert result["grid"][0]["observed_bounds_pp"] == [None, 0]
    assert result["grid"][0]["measured_threshold_status"] == "below"
    assert result["grid"][1]["observed_bounds_pp"] == [0, 0]
    assert result["grid"][1]["measured_threshold_status"] == "below"
    assert result["exact_grid_agreement"] is True

    at_zero = {
        "9": {"lower": 0, "upper": "", **after_outcome("right_censored"), "source_ref": "fixture"}
    }
    retained = module.validate_threshold([points[0]], ["meets"], at_zero, 0)
    assert retained["grid"][0]["observed_bounds_pp"] == [0, None]
    assert retained["grid"][0]["measured_threshold_status"] == "meets"


def test_threshold_cannot_bridge_missing_grid_points(setup_audited_inputs):
    module, *_ = setup_audited_inputs
    points = [{"ph": ph, "case_id": str(ph)} for ph in (9, 10, 11)]
    outcomes = {
        "9": {**after_outcome(value=90), "source_ref": "fixture"},
        "11": {**after_outcome(value=65), "source_ref": "fixture"},
    }
    result = module.validate_threshold(points, ["meets", "meets", "below"], outcomes, 80)
    assert result["exact_grid_agreement"] is None
    assert result["grid"][1]["observed_bounds_pp"] is None
    assert [(e["ph"], e["agreement"]) for e in result["adjacent_transitions"]] == [
        ([9, 10], "unadjudicated"),
        ([10, 11], "unadjudicated"),
    ]


@pytest.mark.parametrize(
    "change",
    ("missing_point", "changed_buffer", "no_grid", "multiple_stages", "new_grid", "new_buffer"),
)
def test_registered_ph_profile_rejects_nonpanel_group(calibrated_profiles, change):
    module, snapshot, model, plan, prior, issued, grid = calibrated_profiles
    rows, inputs = profile_cases("f", 3, grid)
    registration = {"ph_profile_grid": grid}
    if change == "missing_point":
        rows.pop()
    elif change == "changed_buffer":
        inputs[rows[1]["case_id"]]["exposure_metadata_json"] = json.dumps(
            {"buffer": "Tris", "buffer_molar": 0.05}
        )
    elif change == "multiple_stages":
        inputs[rows[1]["case_id"]]["protocol_steps_json"] = json.dumps(
            [{"step": "alkaline treatment"}, {"step": "alkaline retreatment"}]
        )
    elif change == "no_grid":
        registration = {}
    elif change == "new_grid":
        grid = [9.0, 11.0]
        rows, inputs = profile_cases("f", 3, grid)
        registration = {"ph_profile_grid": grid}
    elif change == "new_buffer":
        for value in inputs.values():
            value["exposure_metadata_json"] = json.dumps({"buffer": "Tris", "buffer_molar": 0.05})
    final = plan(
        "final",
        "final_test",
        rows,
        input_values=inputs,
        radius_report=issued,
        registration_overrides=registration,
    )
    with pytest.raises(ValueError, match="grid|buffer|exposure|condition|fixed"):
        module.registered_ph_profiles(snapshot, prior, issued, final, model, 80)


def test_final_withholds_empirical_bounds_without_quantitative_outcomes(calibrated_pair):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    final_plan = plan(
        "final",
        "final_test",
        [cohort_case("f", i) for i in range(3)],
        radius_report=report,
        overrides={
            0: {"outcome_status": "failed"},
            1: {"outcome_status": "not_measured"},
            2: after_outcome("qualitative", qualitative_outcome="fixture qualitative evidence"),
        },
    )
    result = module.evaluate(snapshot, calibration_plan, report, final_plan, model)
    assert result["status"] == "final_no_quantitative_outcomes"
    assert result["cases_with_outcome_records"] == 3
    assert result["cases_with_quantitative_outcomes"] == 0
    assert result["coverage_counts"]["indeterminate"] == 3
    assert result["empirical_group_coverage_bounds"] is None


def test_final_group_uses_miss_and_unavailable_rows_without_dropping_group(calibrated_pair):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    rows = [cohort_case("f", i) for i in range(3)]
    rows.extend(
        dict(row, case_id=row["case_id"] + "-repeat", condition_id=row["condition_id"] + "-repeat")
        for row in rows[:2]
    )
    final_plan = plan(
        "final",
        "final_test",
        rows,
        radius_report=report,
        overrides={3: after_outcome(value=60), 4: None},
    )
    result = module.evaluate(snapshot, calibration_plan, report, final_plan, model)
    assert result["status"] == "final_outcomes_pending"
    assert result["cases_with_quantitative_outcomes"] == 4
    assert result["coverage_counts"] == {
        "confirmed_covered": 1,
        "confirmed_miss": 1,
        "indeterminate": 1,
    }
    assert result["empirical_group_coverage_bounds"] == pytest.approx([1 / 3, 2 / 3])


def test_final_requires_same_lock_as_issued_calibration(calibrated_pair, monkeypatch):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    final_plan = plan(
        "final", "final_test", [cohort_case("f", i) for i in range(3)], radius_report=report
    )
    original_batch = module.registered_batch

    def register_then_change_lock(snapshot, plan, model, role):
        batch = original_batch(snapshot, plan, model, role)
        if role == "calibration":
            lock = model.with_name("lock_manifest.json")
            lock.write_bytes(lock.read_bytes() + b"\n")
        return batch

    monkeypatch.setattr(module, "registered_batch", register_then_change_lock)
    with pytest.raises(
        ValueError, match="same frozen snapshot and model lock|does not bind the registered model"
    ):
        module.evaluate(snapshot, calibration_plan, report, final_plan, model)


@pytest.mark.parametrize(
    "shared_field",
    ("case_id", "family_id", "parent_id", "sequence_sha256", "independent_group_id"),
)
def test_final_rejects_overlap(calibrated_pair, shared_field):
    module, snapshot, model, plan, cal_rows, calibration_plan, report = calibrated_pair
    rows = [cohort_case("f", i) for i in range(3)]
    value = cal_rows[0][shared_field]
    if shared_field == "family_id":
        value = value.upper()
    rows[0][shared_field] = value
    if shared_field == "sequence_sha256":
        rows[0]["family_evidence"] = cal_rows[0]["family_evidence"]
    final_plan = plan("final", "final_test", rows, radius_report=report)
    with pytest.raises(ValueError, match="overlap|disjoint"):
        module.evaluate(snapshot, calibration_plan, report, final_plan, model)


def test_final_rejects_tampered_radius_even_if_final_receipt_is_rehashed(calibrated_pair):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    payload = json.loads(report.read_text())
    write_json(report, payload | {"radius_pp": 900})
    final_plan = plan(
        "final",
        "final_test",
        [cohort_case("f", i) for i in range(3)],
        radius_report=report,
    )
    with pytest.raises(ValueError, match="calibration|Calibration"):
        module.evaluate(snapshot, calibration_plan, report, final_plan, model)


@pytest.mark.parametrize(
    "registration_overrides",
    [
        {"group_sampling_protocol": "a different synthetic procedure"},
        {"calibration_sha256": "f" * 64},
        {
            "reserved_at": "2025-01-04T09:00:00Z",
            "prediction_registered_at": CAL_MEASURED,
        },
    ],
)
def test_final_registration_binds_calibration_protocol_and_time(
    calibrated_pair,
    registration_overrides,
):
    module, snapshot, model, plan, _, calibration_plan, report = calibrated_pair
    final_plan = plan(
        "final",
        "final_test",
        [cohort_case("f", i) for i in range(3)],
        radius_report=report,
        registration_overrides=registration_overrides,
    )
    with pytest.raises(ValueError, match="protocol|receipt|calibration|Calibration"):
        module.evaluate(snapshot, calibration_plan, report, final_plan, model)


def test_fresh_result_hash_requires_separate_manifest_but_legacy_still_works(setup_audited_inputs):
    module, snapshot, model, plan = setup_audited_inputs
    batch = plan("cal", "calibration", [cohort_case("c", i) for i in range(3)], bind_inputs=False)
    registration = batch / "registration.json"
    record = json.loads(registration.read_text())
    record["results_sha256"] = fingerprint(batch / "results.csv")
    (batch / "results_manifest.json").unlink()
    write_json(registration, record)
    with pytest.raises(ValueError, match="separate result manifest"):
        module.audit(snapshot, batch, model)

    record.pop("reservation_mode")
    record["reserved_at"] = "2024-12-20T12:00:00Z"
    record["first_project_supervised_use_at"] = "2024-12-21T12:00:00Z"
    write_json(registration, record)
    assert module.audit(snapshot, batch, model)["status"] == "consistency_checks_passed"
    scorer = import_module("mac_training_external")
    assert scorer.score_outcomes(snapshot, batch, model)["pooled_interval_mae_pp"] == 10


@pytest.mark.parametrize("status", ["unmeasured", "measured"])
def test_external_score_rejects_all_foreign_endpoint_cases(setup_audited_inputs, status):
    _, snapshot, model, plan = setup_audited_inputs
    scorer = import_module("mac_training_external")
    rows = [cohort_case("c", i) for i in range(3)]
    rows[0]["unit"] = "fraction"
    batch = plan("batch", "standalone", rows)
    if status == "unmeasured":
        (batch / "results.csv").unlink()
        (batch / "results_manifest.json").unlink()
    with pytest.raises(
        ValueError, match="Every registered case must use the approved endpoint and unit"
    ):
        scorer.score_outcomes(snapshot, batch, model)


def test_external_score_checks_result_manifest_after_audit(setup_audited_inputs, monkeypatch):
    _, snapshot, model, plan = setup_audited_inputs
    scorer = import_module("mac_training_external")
    batch = plan("batch", "standalone", [cohort_case("c", i) for i in range(3)])
    original_audit = scorer.audit

    def audit_then_change_receipt(snapshot, plan, model):
        evidence = original_audit(snapshot, plan, model)
        receipt = plan / "results_manifest.json"
        receipt.write_bytes(receipt.read_bytes() + b"\n")
        return evidence

    monkeypatch.setattr(scorer, "audit", audit_then_change_receipt)
    with pytest.raises(ValueError, match="results_manifest.json changed after audit"):
        scorer.score_outcomes(snapshot, batch, model)


def test_external_score_uses_nearest_bound_and_counts_only_quantitative_families(
    setup_audited_inputs,
):
    _, snapshot, model, plan = setup_audited_inputs
    scorer = import_module("mac_training_external")
    batch = plan(
        "batch",
        "standalone",
        [cohort_case("c", i) for i in range(4)],
        overrides={
            0: after_outcome("interval", lower=75, upper=112),
            1: after_outcome("right_censored", lower=95),
            2: {"outcome_status": "failed"},
        },
    )
    result = scorer.score_outcomes(snapshot, batch, model)
    assert result["per_family_metrics"]["family-c-0"]["interval_mae_pp"] == 0
    assert result["per_family_metrics"]["family-c-1"]["interval_rmse_pp"] == 15
    assert result["pooled_interval_mae_pp"] == pytest.approx(25 / 3)
    assert result["quantitative_family_floor_met"] is True


def test_external_ph_support_uses_the_matched_temperature_and_duration(setup_audited_inputs):
    scorer = import_module("mac_training_external")
    base = {
        "exposure_temperature_c": "37.0",
        "exposure_duration_h": "1.0",
        "readout_protocol_json": '{"substrate":"xylan","ph":8}',
        "study_id": "matched-study",
    }
    training = [
        {**base, "exposure_ph": "9"},
        {**base, "exposure_ph": "10", "readout_protocol_json": "{}"},
        {**base, "exposure_ph": "11", "exposure_duration_h": "2.0"},
    ]
    case = {
        **base,
        "exposure_ph": "11",
        "readout_protocol_json": '{"ph":8,"substrate":"xylan"}',
    }
    support = scorer.matched_ph_support(case, training)
    assert support == {
        "ph_status": "outside_observed_ph_span",
        "observed_ph": [9.0, 10.0],
        "training_observations": 2,
        "training_studies": 1,
        "exact_readout_training_observations": 1,
    }
    different_duration = {**case, "exposure_duration_h": "0.5"}
    assert (
        scorer.matched_ph_support(different_duration, training)["ph_status"]
        == "no_matched_temperature_and_duration"
    )


def test_formulation_support_excludes_mixed_curves_and_stock_concentration(setup_audited_inputs):
    scorer = import_module("mac_training_external")
    base = {
        "study_id": "source-study",
        "source_id": "source-study",
        "construct_id": "enzyme",
        "batch_id": "series-a",
        "exposure_alkali": "buffered",
        "exposure_alkali_molar": "",
        "exposure_cycles": "",
        "exposure_temperature_c": "37",
        "exposure_duration_h": "1.0",
        "exposure_metadata_json": '{"buffer":"glycine-NaOH","buffer_molar":0.05}',
        "protocol_steps_json": "[]",
        "readout_id": "substrate-1-ph8",
        "readout_protocol_json": '{"substrate":"xylan","ph":8}',
        "denominator": "same untreated enzyme",
    }
    rows = [
        {**base, "observation_id": "a1", "exposure_ph": "9"},
        {**base, "observation_id": "b1", "batch_id": "series-b", "exposure_ph": "10"},
        {**base, "observation_id": "s1", "exposure_ph": "11"},
        {**base, "observation_id": "r1", "exposure_ph": "12", "readout_protocol_json": "{}"},
    ]
    overlay = {
        row["observation_id"]: {
            "reviewed_buffer_name": "Glycine–NaOH",
            "reviewed_exposure_buffer_molar": "" if row["observation_id"] == "s1" else "0.05",
        }
        for row in rows
    }
    query = {
        **base,
        "exposure_ph": "9.5",
        "exposure_metadata_json": '{"buffer":"glycine-NaOH","buffer_concentration_molar":0.05}',
    }
    result = scorer.formulation_support(query, rows, overlay)
    assert result["same_buffer_name"]["observed_ph"] == [9, 10, 11, 12]
    assert result["same_buffer_name_and_concentration"]["observed_ph"] == [9, 10, 12]
    assert result["also_same_readout_and_denominator"]["observed_ph"] == [9, 10]
    assert result["recorded_panel_brackets"] == []

    rows[1]["batch_id"] = "series-a"
    result = scorer.formulation_support(query, rows, overlay)
    assert len(result["recorded_panel_brackets"]) == 1
    assert result["recorded_panel_brackets"][0]["observed_ph"] == [9, 10]

    result = scorer.formulation_support(
        {**query, "denominator": "different control"}, rows, overlay
    )
    assert result["also_same_readout_and_denominator"]["training_observations"] == 0
