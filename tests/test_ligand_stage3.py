"""Commercial resin comparisons and cost-accounting safeguards."""

import csv
import json
import subprocess
import sys
from importlib import import_module
from pathlib import Path

import pytest


@pytest.fixture
def stage(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    return import_module("ligand_stage3")


def test_reference_effects(stage):
    rows = stage.read(stage.SOURCE)
    r = stage.public_results(rows)
    assert r["source_rows"] == 27 and all(row["url"].startswith("https://") for row in rows)
    a = r["A"]
    assert a["cycle_1_delta_mg_ml"] == 17.9
    assert a["cycle_100_delta_mg_ml"] == 21.5
    assert a["difference_in_change_mg_ml"] == 3.6
    assert a["cycle_100_retention_delta_pp"] == pytest.approx((62.3 / 68.2 - 40.8 / 50.3) * 100)
    assert a["pcc_retention_delta_pp"] == 8
    assert r["G"]["delta_mg_ml"] is None
    assert r["L"]["mAb_initial_delta_mg_ml"] == 37
    assert r["L"]["accelerated_equivalent_80_retention_delta_pp"] == 40
    assert r["L"]["loaded_endpoint_delta_mg_ml"] is None
    assert r["project_measurements"] == 0 and r["project_cost_per_qualified_g"] is None
    lead = next(row for row in rows if row["qualifier"] == "ambiguous")
    assert lead["material"] == "Zetarose Protein G Elevate" and not lead["value"]


@pytest.mark.parametrize(
    "key,value",
    [
        ("readout", "SBC_mg_ml"),
        ("value", "NaN"),
        ("value", "0"),
        ("rt_min", "6"),
        ("qualifier", "lower_bound"),
        ("analyte", "Fab"),
        ("cycle", "51"),
        ("context", "no feed"),
        ("material", "MabSelect PrismA"),
    ],
)
def test_no_cross_assay_substitution(stage, key, value):
    rows = stage.read(stage.SOURCE)
    rows[0][key] = value
    with pytest.raises(ValueError):
        stage.public_results(rows)


def test_check_reported_retention(stage):
    rows = stage.read(stage.SOURCE)
    rows[2]["reported_retention_pct"] = "83"
    with pytest.raises(ValueError, match="printed retention"):
        stage.public_results(rows)


def test_no_prior_results_in_project_templates(stage):
    matrix = list(stage.template())
    cells = {(r["family"], r["material"], r["arm"], r["timepoint"]) for r in matrix}
    assert len(matrix) == len(cells) == 36
    assert all(not r[field] for r in matrix for field in stage.OBS)
    assert {r["arm"] for r in matrix} == {"buffer", "feed"}
    costs = list(stage.template(cost=True))
    assert len(costs) == 6 and {r["arm"] for r in costs} == {"feed"}
    with pytest.raises(ValueError):
        stage.ledger(costs)


@pytest.fixture
def ledger(stage):
    # Fictitious values only, for a unit test of accounting arithmetic.
    row = next(stage.template(cost=True))
    row.update(
        block_id="block",
        column_id="col",
        resin_lot="r",
        analyte_id="x",
        policy_id="locked",
        currency="CNY",
        planned_cycles="2",
        min_dbc10_mg_ml="15",
        min_recovery_pct="80",
        min_purity_pct="90",
        cycle="1",
        dbc10_mg_ml="15",
        target_loaded_g="10",
        target_recovered_g="8",
        purity_pct="90",
        other_qc_pass="1",
        resin_cost="10",
        cleaning_cost="2",
        downtime_cost="1",
        raw_record_ref="dummy",
    )
    return [row, dict(row, resin_cost="0", cycle="2")]


@pytest.mark.parametrize(
    "reason",
    [
        {"target_recovered_g": "7"},
        {"purity_pct": "89.9"},
        {"dbc10_mg_ml": "14.9"},
        {"other_qc_pass": "0"},
    ],
)
def test_failed_cycles_still_cost_money(stage, ledger, reason):
    ledger[1].update(reason)
    (one,) = stage.ledger(ledger[::-1])
    assert one["total_cost"] == "16" and one["qualified_target_g"] == "8"
    assert one["qualified_cycles"] == 1 and one["cost_per_qualified_g"] == "2"
    ledger[0].update(reason)
    assert stage.ledger(ledger)[0]["cost_per_qualified_g"] is None


@pytest.mark.parametrize(
    "key,value",
    [
        ("cycle", "1"),
        ("cycle", "3"),
        ("arm", "buffer"),
        ("target_loaded_g", "0"),
        ("target_recovered_g", "11"),
        ("resin_cost", "10"),
        ("cleaning_cost", "-1"),
        ("downtime_cost", ""),
        ("dbc10_mg_ml", "inf"),
        ("other_qc_pass", "unknown"),
        ("purity_pct", "101"),
        ("min_purity_pct", "80"),
        ("currency", "USD"),
        ("column_id", "another"),
        ("policy_id", "revised"),
        ("resin_lot", "another"),
    ],
)
def test_reject_unusable_ledgers(stage, ledger, key, value):
    ledger[1][key] = value
    with pytest.raises(ValueError):
        stage.ledger(ledger)


@pytest.fixture
def observations(stage):
    # Fictional software fixtures only. No project observations are written.
    rows = [r for r in stage.template() if r["family"] == "A"]
    for i, r in enumerate(rows):
        time = i % 3
        r.update(
            block_id="fixture",
            column_id=f"col{i // 3}",
            resin_lot=f"lot{i // 6}",
            analyte_id="sample",
            assay_lot="assay",
            assay_protocol="v1",
            bed_ml="2",
            rt_min="3",
            breakthrough_pct="10",
            planned_final_cycle="9",
            cycle=("0", "4", "9")[time],
            raw_record_ref=f"row{i}",
            dbc10_mg_ml=str(((20, 18, 16), (30, 28, 27))[i // 6][time]),
        )
        if time:
            r.update(cip_protocol="mock", agent="mock", concentration_M="1", contact_min="2")
            if r["arm"] == "feed":
                r.update(feed_lot="feed", target_loaded_g="10", target_recovered_g=str(8 + i // 6))
    return rows


def test_paired_arms(stage, observations):
    buffer, feed = stage.observations(observations[::-1])
    assert buffer["scope"] == feed["scope"] == "same_cip"
    assert buffer["timepoints"]["endpoint"]["recovery_pct"] == [None, None]
    assert feed["timepoints"]["baseline"]["recovery_delta_pp"] is None
    assert feed["timepoints"]["baseline"]["retention_pct"] == [100, 100]
    end = feed["timepoints"]["endpoint"]
    assert end["dbc10_mg_ml"] == [16, 27] and end["dbc10_delta_mg_ml"] == 11
    assert end["retention_pct"] == [80, 90] and end["retention_delta_pp"] == 10
    assert end["recovery_pct"] == [80, 90] and end["recovery_delta_pp"] == 10
    assert stage.observations([r for r in observations if r["arm"] == "feed"]) == [feed]


def test_frontal_analysis_and_missing_optional_measurements(stage, observations):
    row = observations[11]
    row.update(
        breakthrough_ml="28",
        void_ml="1",
        assay_conc_mg_ml="2",
        target_recovered_g="",
        assay_temp_C="15",
        dbc10_mg_ml="",
    )
    end = stage.observations(observations)[1]["timepoints"]["endpoint"]
    assert end["dbc10_mg_ml"] == [16, 27]
    assert end["recovery_pct"] == [80, None] and end["recovery_delta_pp"] is None
    row.update(dbc10_mg_ml="15.0")
    with pytest.raises(ValueError, match="frontal"):
        stage.observations(observations)


def test_distinguish_cip_scope(stage, observations):
    for row in observations[10:]:
        row.update(contact_min="4")
    buffer, feed = stage.observations(observations)
    assert buffer["scope"] == "same_cip" and feed["scope"] == "material_plus_process"
    for row in observations[10:]:
        row.update(contact_min="")
    assert stage.observations(observations)[1]["scope"] == "cip_unresolved"


def test_observations_cli_preserves_raw_input(stage, observations, tmp_path):
    path = tmp_path / "rows.csv"
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(observations[0]))
        writer.writeheader()
        writer.writerows(observations)
    data = path.read_bytes()
    raw = subprocess.check_output([sys.executable, stage.__file__, "--observations", path])
    assert json.loads(raw) == stage.observations(observations)
    assert path.read_bytes() == data


def test_two_blocks_output_separately(stage, observations):
    second = [
        dict(r, column_id="B-" + r["column_id"], block_id="second", assay_lot="second-lot")
        for r in observations
    ]
    report = stage.observations(observations + second)
    assert len(report) == 4 and {r["assay_lot"] for r in report} == {"assay", "second-lot"}
    second[0]["column_id"] = observations[0]["column_id"]
    with pytest.raises(ValueError, match="Column reused"):
        stage.observations(observations + second)


def test_paired_triples_required(stage, observations):
    for bad in ([], observations[1:], observations + observations[:1], list(stage.template())):
        with pytest.raises(ValueError):
            stage.observations(bad)


@pytest.mark.parametrize(
    "i,change",
    [
        (0, {"dbc10_mg_ml": "0"}),
        (0, {"cycle": "1"}),
        (0, {"raw_record_ref": ""}),
        (1, {"column_id": "another"}),
        (1, {"column_id": "col1"}),
        (1, {"feed_lot": "feed"}),
        (1, {"target_loaded_g": "2"}),
        (1, {"rt_min": "2"}),
        (1, {"assay_lot": "other"}),
        (2, {"analyte_id": "other"}),
        (2, {"resin_lot": "other"}),
        (2, {"cycle": "8"}),
        (3, {"bed_ml": "0"}),
        (4, {"cycle": "5"}),
        (4, {"breakthrough_pct": "5"}),
        (5, {"target_loaded_g": "0"}),
        (5, {"target_recovered_g": "11"}),
        (6, {"block_id": "other"}),
        (8, {"assay_protocol": "other"}),
        (8, {"bed_ml": "1"}),
        (10, {"feed_lot": "other"}),
        (11, {"feed_lot": ""}),
        (11, {"dbc10_mg_ml": "NaN"}),
        (11, {"cip_protocol": "changed"}),
        (11, {"void_ml": "0.5"}),
        (11, {"void_ml": "2", "breakthrough_ml": "1", "assay_conc_mg_ml": "1"}),
    ],
)
def test_bad_pair_rejected(stage, observations, i, change):
    observations[i].update(change)
    with pytest.raises(ValueError):
        stage.observations(observations)


def test_never_overwrite_measurements(stage, tmp_path, monkeypatch):
    monkeypatch.setattr(stage, "OUT", tmp_path)
    stage.build()
    paths = [tmp_path / name for name in ("observation_template.csv", "cost_template.csv")]
    for path in paths:
        path.write_text("column_id,example\nmy_column,recorded\n")
    with pytest.warns(UserWarning, match="Existing template preserved") as notes:
        stage.build()
    assert len(notes) == 2
    assert all(path.read_text() == "column_id,example\nmy_column,recorded\n" for path in paths)
