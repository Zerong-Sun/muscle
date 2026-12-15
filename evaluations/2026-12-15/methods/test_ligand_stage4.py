"""Independent review and CLI checks with fictional fixtures only."""

import csv
import hashlib
import json
import math
import subprocess
import sys
from copy import deepcopy
from importlib import import_module

import pytest
import test_ligand_stage3_pairs as fixtures

pairs = fixtures.pairs
observations = fixtures.observations
costs = fixtures.costs


@pytest.fixture
def stage(pairs):
    return import_module("ligand_stage4")


@pytest.fixture
def study(stage, observations, costs):
    pytest.importorskip("scipy.stats")
    template = stage.draft("A")
    template.update(
        status="locked",
        locked_before_outcomes=True,
        expected_scope="same_cip",
        planned_confirmation_n=3,
        cip_protocols=["mock", "mock"],
        process={
            "cip": [{k: observations[i][k] for k in stage.pairs.CIP} for i in (1, 7)],
            "interim_cycle": 1,
            "feed_conc_mg_ml": 1,
            "target_loaded_g": {"interim": "10", "endpoint": 10},
        },
        ledger_required=True,
        currency="CNY",
        conditions={k: observations[0][k] for k in stage.CONDITIONS},
        **dict.fromkeys(stage.PHASE_REQUIREMENTS, "mock"),
    )
    template["limits"] = dict(
        initial_ratio_pct=100,
        retention_delta_pp=5,
        endpoint_delta_mg_ml=5,
        min_dbc10_mg_ml=20,
        min_recovery_pct=80,
        min_purity_pct=95,
        max_off_target_pct=2,
        max_pressure_drop_bar=3,
        max_leached_ligand_ppm=4,
        max_hcp_ppm=5,
    )
    registry, rows, ledger = [], [], []
    for i in range(6):
        block = f"b{i}"
        registry.append(
            dict(
                family="A",
                phase="pilot" if i < 3 else "confirmation",
                block_id=block,
                blind_id=f"blind-{i}",
                record_status="complete",
                review_ref=f"review-{i}",
                failure_reason="",
            )
        )
        offset = (i + 3) % 6
        for raw in observations + costs:
            row = dict(raw, block_id=block)
            for key in ("column_id", "resin_lot", "raw_record_ref", "feed_lot"):
                if row[key]:
                    row[key] = f"{block}-{row[key]}"
            if raw["column_id"] == "column-3" and raw["cycle"] in {"0", "3"}:
                row["dbc10_mg_ml"] = str(int(raw["dbc10_mg_ml"]) + offset)
            if "timepoint" in row:
                if row["feed_lot"]:
                    row.update(
                        off_target_pct="2",
                        pressure_drop_bar="3",
                        leached_ligand_ppm="4",
                        hcp_ppm="5",
                    )
                rows.append(row)
            else:
                row["other_qc_pass"] = "1"
                ledger.append(row)
    return dict(observations=rows, registry=registry, spec=template, costs=ledger)


def test_drafts_are_unlocked_per_product(stage):
    for family, products in stage.BASE.PAIRS.items():
        spec = stage.draft(family)
        assert spec["materials"] == list(products)
        assert spec["status"] == "draft"
        assert spec["locked_before_outcomes"] is False
        assert spec["planned_confirmation_n"] is None
        assert spec["ledger_required"] is spec["currency"] is None
        assert all(v is None for r in spec["process"]["cip"] for v in r.values())
        assert all(v is None for v in spec["limits"].values())


def test_two_sided_intervals(stage):
    pytest.importorskip("scipy.stats")
    result = stage.paired_interval([1, 2, 3])
    assert result["sample_sd"] == 1
    half = 4.302652729696142 / math.sqrt(3)
    assert result["lower95"] == pytest.approx(2 - half)
    assert result["upper95"] == pytest.approx(2 + half)
    for values in ([1], [2, 2, 2]):
        interval = stage.paired_interval(values)
        assert interval["lower95"] is interval["upper95"] is None
    for values in ([], [1, float("nan")], [float("inf")]):
        with pytest.raises(ValueError):
            stage.paired_interval(values)


@pytest.mark.parametrize(
    "sd,width,precision,power,joint",
    [(0.1, 5, 3, 3, 3), (5, 5, 7, 10, 10), (5, 2, 27, 10, 27), (10, 5, 18, 34, 34)],
)
def test_planning_respects_both_constraints(stage, sd, width, precision, power, joint):
    pytest.importorskip("scipy.stats")
    result = stage.planning(sd, half_width=width)
    assert result["evidence"] == "hypothetical_only"
    assert result["precision_n"] == precision
    assert result["power80_n"] == power
    assert result["joint_n"] == joint
    assert result["achieved_width_pp"] <= width
    assert 0.8 <= result["primary_power"] <= 1
    if sd == width == 5:
        assert result["primary_power"] == pytest.approx(0.8030962086759168)


def test_invalid_planning_parameters(stage):
    pytest.importorskip("scipy.stats")
    for args in [(0,), (1, -1), (2, 5, math.inf), (math.nan, 2, 3)]:
        with pytest.raises(ValueError):
            stage.planning(*args)


def test_separate_phases_and_no_release(stage, study):
    original = deepcopy(study)
    result = stage.review(**study)
    assert study == original
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    assert result["status"] == "meets_statistical_criteria_pending_review"
    assert result["release_authorized"] is False
    assert result["quality_flags"] == result["unsupported_limits"] == []
    confirmation = result["phases"]["confirmation"]
    assert confirmation["pairs"][0]["feed_minus_buffer_delta_pp"] == 10
    assert confirmation["intervals"]["initial_ratio_pct"]["mean"] == 127.5
    assert confirmation["intervals"]["endpoint_delta_mg_ml"]["mean"] == 12
    assert confirmation["intervals"][stage.PRIMARY]["n"] == 3
    pilot = result["phases"]["pilot"]
    assert pilot["intervals"]["endpoint_delta_mg_ml"]["mean"] == 15
    assert pilot["intervals"][stage.PRIMARY]["n"] == 3
    study["costs"] = None
    no_costs = stage.review(**study)
    assert no_costs["phases"] == result["phases"]
    assert no_costs["status"] == "hold_missing_ledger"
    assert no_costs["missing_required_ledger"] is True
    assert all(b["economics"] is None for b in no_costs["validated_blocks"])
    study["spec"].update(ledger_required=False, currency=None)
    stat_only = stage.review(**study)
    assert stat_only["status"] == "meets_statistical_criteria_pending_review"
    assert stat_only["missing_required_ledger"] is False


@pytest.mark.parametrize(
    "n,status", [(1, "feasibility_only"), (2, "feasibility_only"), (3, "pilot_only")]
)
def test_partial_pilot(stage, study, n, status):
    result = stage.review(study["observations"][: 12 * n], study["registry"][:n], stage.draft("A"))
    assert result["status"] == status
    assert result["release_authorized"] is False
    assert set(result["phases"]) == {"pilot"}


def test_missing_data_and_declared_failure_keep_denominator(stage, study):
    study["observations"] = study["observations"][:-12]
    missing = stage.review(**study)
    assert missing["blocks_without_data"] == ["b5"]
    assert missing["registered"] == 6
    assert missing["status"] == "hold_incomplete_or_failed"
    study["registry"][-1].update(record_status="failed", failure_reason="lost data")
    failed = stage.review(**study)
    assert failed["failures"] == study["registry"][-1:]
    assert "phases" not in failed
    assert failed["release_authorized"] is False


def test_same_lot_pilot_keeps_column_level_scope(stage, study):
    rows = study["observations"][:36]
    for r in rows:
        for name in ("resin_lot", "feed_lot"):
            r[name] = r[name].replace(r["block_id"], "same")
    result = stage.review(rows, study["registry"][:3], stage.draft("A"))
    assert result["status"] == "pilot_only"
    assert "no lot-level inference" in result["pilot_scope"]
    assert result["release_authorized"] is False


def test_registered_product_and_process_comparison(stage, study):
    study["costs"] = None
    for r in study["observations"]:
        if r["material"] == stage.BASE.PAIRS["A"][1] and r["cycle"] != "0":
            r["cip_protocol"] = "alternative"
    study["spec"].update(
        expected_scope="material_plus_process",
        cip_protocols=["mock", "alternative"],
        ledger_required=False,
    )
    study["spec"]["process"]["cip"][1]["cip_protocol"] = "alternative"
    result = stage.review(**study)
    assert {b["scope"] for b in result["validated_blocks"]} == {"material_plus_process"}
    assert result["release_authorized"] is False


@pytest.mark.parametrize(
    "key,value",
    [
        ("family", "L"),
        ("phase", "unregistered"),
        ("block_id", "b0"),
        ("blind_id", "blind-0"),
        ("blind_id", "blind-0 "),
        ("blind_id", " blind-0"),
        ("block_id", "b5 "),
        ("review_ref", " pending "),
        ("review_ref", " review-5"),
        ("record_status", "failed"),
        ("failure_reason", "contradiction"),
    ],
)
def test_registry_rejects_duplicates_placeholders_and_conflicts(stage, study, key, value):
    study["registry"][-1][key] = value
    with pytest.raises(ValueError):
        stage.review(**study)


def test_unregistered_measurements_and_confirmation_without_pilot(stage, study):
    with pytest.raises(ValueError):
        stage.review(study["observations"], study["registry"][:-1], study["spec"])
    with pytest.raises(ValueError):
        stage.review(study["observations"][36:], study["registry"][3:], study["spec"])


@pytest.mark.parametrize(
    "key,value",
    [
        ("planned_confirmation_n", 4),
        ("planned_confirmation_n", 3.0),
        ("primary", "other"),
        ("analysis", "after_outcomes"),
        ("status", "draft"),
        ("freeze_ref", "unknown"),
        ("sample_size_ref", None),
        ("pilot_report_ref", ""),
        ("locked_before_outcomes", 1),
        ("policy_id", "wrong"),
        ("expected_scope", "material_plus_process"),
        ("cip_protocols", ["mock", "other"]),
        ("materials", ["MabSelect PrismA", "MabSelect SuRe LX"]),
        ("ledger_required", 1),
        ("ledger_required", None),
        ("currency", "USD"),
        ("currency", "NA"),
        ("process", None),
    ],
)
def test_unverified_or_mismatched_plan_rejected(stage, study, key, value):
    study["spec"][key] = value
    with pytest.raises(ValueError):
        stage.review(**study)


@pytest.mark.parametrize(
    "key,value",
    [
        ("min_dbc10_mg_ml", 0),
        ("min_recovery_pct", 81),
        ("max_pressure_drop_bar", -1),
        ("max_off_target_pct", 101),
        ("retention_delta_pp", False),
        ("initial_ratio_pct", math.inf),
        ("unknown", 0),
    ],
)
def test_invalid_or_inconsistent_thresholds(stage, study, key, value):
    study["spec"]["limits"][key] = value
    with pytest.raises(ValueError):
        stage.review(**study)


def test_below_threshold_and_no_variation(stage, study):
    study["spec"]["limits"]["endpoint_delta_mg_ml"] = 10
    result = stage.review(**study)
    assert result["unsupported_limits"] == ["endpoint_delta_mg_ml"]
    assert result["status"] == "insufficient_interval_evidence"
    study["costs"] = None
    study["spec"]["ledger_required"] = False
    for row in study["observations"][36:]:
        if row["column_id"].endswith("column-3") and row["cycle"] == "0":
            row["dbc10_mg_ml"] = "50"
    unsupported = stage.review(**study)
    assert "initial_ratio_pct" in unsupported["unsupported_limits"]
    assert unsupported["release_authorized"] is False


def test_quality_flagging_both_products_and_failed_ledger(stage, study):
    study["observations"][40]["hcp_ppm"] = ""
    study["observations"][-1]["off_target_pct"] = "2.01"
    study["costs"][-2]["other_qc_pass"] = "0"
    result = stage.review(**study)
    assert result["status"] == "hold_quality"
    flags = result["quality_flags"]
    assert {r["reason"] for r in flags} == {"missing", "outside_limit", "nonqualifying_cycle"}
    assert flags[0]["metric"] == "hcp_ppm" and flags[0]["timepoint"] == "interim"
    assert flags[1]["metric"] == "off_target_pct" and flags[1]["timepoint"] == "endpoint"
    assert flags[0]["material"] != flags[1]["material"]
    assert result["release_authorized"] is False
    first, middle, last = result["validated_blocks"][3:]
    for block in (first, last):
        assert block["economics"] is None
        assert block["economics_status"] == "withheld_quality"
    assert middle["economics_status"] == "checked_against_plan"


def test_bad_qc_overrides_a_fully_passing_ledger(stage, study):
    study["observations"][-1]["hcp_ppm"] = "100"
    report = stage.review(**study)
    assert report["status"] == "hold_quality"
    last = report["validated_blocks"][-1]
    assert last["economics_status"] == "withheld_quality"
    assert last["economics"] is None
    study["costs"] = None
    no_ledger = stage.review(**study)
    assert no_ledger["status"] == "hold_quality"
    assert no_ledger["missing_required_ledger"] is True


@pytest.mark.parametrize(
    "key,value",
    [
        ("agent", "other"),
        ("contact_min", "3"),
        ("cip_approval_ref", "different"),
        ("cip_temp_C", "21"),
        ("cip_pH", "8"),
        ("concentration_M", "2"),
        ("feed_conc_mg_ml", "2"),
        ("target_loaded_g", "12"),
    ],
)
def test_uniform_deviations_rejected(stage, study, key, value):
    study["costs"] = None
    study["spec"]["ledger_required"] = False
    for row in study["observations"]:
        if row[key]:
            row[key] = value
    with pytest.raises(ValueError, match=key):
        stage.review(**study)


@pytest.mark.parametrize(
    "field,bad",
    [
        ("cip", [None, None]),
        ("cip", [{}]),
        ("interim_cycle", 2),
        ("interim_cycle", True),
        ("target_loaded_g", {"interim": 10}),
        ("target_loaded_g", {"interim": 10, "endpoint": 12}),
    ],
)
def test_incomplete_process_plan(stage, study, field, bad):
    study["spec"]["process"][field] = bad
    with pytest.raises(ValueError):
        stage.review(**study)


def test_same_currency_within_one_block_is_not_enough(stage, study):
    for row in study["costs"]:
        if row["block_id"] == "b5":
            row["currency"] = "USD"
    with pytest.raises(ValueError, match="currency"):
        stage.review(**study)


@pytest.mark.parametrize("field", ["resin_lot", "feed_lot"])
@pytest.mark.parametrize("origin", ["b0", "b3"])
def test_no_lot_reuse_in_confirmation(stage, study, field, origin):
    study["costs"] = None
    for r in study["observations"][-12:]:
        r[field] = r[field].replace("b5", origin)
    with pytest.raises(ValueError, match=field):
        stage.review(**study)


def test_reject_different_registered_assay(stage, study):
    study["spec"]["conditions"]["assay_protocol"] = "different"
    with pytest.raises(ValueError, match="assay_protocol"):
        stage.review(**study)


@pytest.mark.parametrize(
    "field,change",
    [
        ("cip_pH", "8"),
        ("assay_temp_C", "21"),
        ("feed_conc_mg_ml", "4"),
        ("target_loaded_g", "12"),
    ],
)
def test_no_unmatched_blocks(stage, study, field, change):
    study["costs"] = None
    for r in study["observations"][-12:]:
        if r[field]:
            r[field] = change
    with pytest.raises(ValueError):
        stage.review(**study)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def test_cli_audit_hashes_and_output_protection(stage, study, tmp_path):
    inputs = {
        k: write_csv(tmp_path / f"{k}.csv", study[k]) for k in ("observations", "registry", "costs")
    }
    inputs["spec"] = tmp_path / "spec.json"
    inputs["spec"].write_text(json.dumps(study["spec"]), encoding="utf-8")
    before = {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in inputs.items()}
    output = tmp_path / "result.json"
    cmd = [sys.executable, "-B", stage.__file__, inputs["observations"], "--output", output]
    for key in ("registry", "spec", "costs"):
        cmd.extend([f"--{key}", inputs[key]])
    subprocess.run(cmd, check=True)
    expected = {"sha256": before, "result": stage.review(**study)}
    assert json.loads(output.read_text()) == expected
    output.write_text("protect this file")
    assert subprocess.run(cmd, capture_output=True).returncode != 0
    assert output.read_text() == "protect this file"
    assert before == {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in inputs.items()}


def test_cli_paired_only_and_missing_sidecar(stage, observations, tmp_path):
    source = write_csv(tmp_path / "input.csv", observations)
    output = tmp_path / "result.json"
    cmd = [sys.executable, "-B", stage.__file__, source, "--output", output]
    for flag in ("--spec", "--registry"):
        result = subprocess.run([*cmd, flag, source], capture_output=True)
        assert result.returncode == 2 and not output.exists()
    subprocess.run(cmd, check=True)
    result = json.loads(output.read_text())
    assert result["result"] == stage.pairs.evaluate(observations)
    assert result["sha256"] == {"observations": hashlib.sha256(source.read_bytes()).hexdigest()}


def test_cli_input_mutation_aborts_before_output(stage, observations, tmp_path, monkeypatch):
    source = write_csv(tmp_path / "input.csv", observations)
    output = tmp_path / "result.json"
    original = stage.pairs.evaluate

    def change_input(*args):
        result = original(*args)
        source.write_bytes(source.read_bytes() + b"\n")
        return result

    monkeypatch.setattr(stage.pairs, "evaluate", change_input)
    monkeypatch.setattr(sys, "argv", [stage.__file__, str(source), "--output", str(output)])
    with pytest.raises(ValueError, match="Input changed"):
        stage.main()
    assert not output.exists()
