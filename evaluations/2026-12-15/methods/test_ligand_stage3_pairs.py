"""All numbers are fictional software fixtures. No records are written to project data."""

import json
from copy import deepcopy
from importlib import import_module
from pathlib import Path

import pytest


@pytest.fixture
def pairs(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parent))
    return import_module("ligand_stage3_pairs")


@pytest.fixture
def observations(pairs):
    rows = [r for r in pairs.base.template() if r["family"] == "A"]
    readings = ((20, 18, 16), (40, 32, 24), (30, 27, 24), (50, 45, 35))
    for i, r in enumerate(rows):
        column, point = divmod(i, 3)
        product = column // 2
        r.update(
            block_id="test",
            column_id=f"column-{column}",
            resin_lot=f"lot-{product}",
            analyte_id="fixture",
            assay_lot="test",
            assay_protocol="example",
            bed_ml="2",
            bed_height_cm="5",
            assay_conc_mg_ml="2",
            assay_pH="7",
            assay_temp_C="20",
            format_subclass_light_chain="mock",
            rt_min="3",
            breakthrough_pct="10",
            planned_final_cycle="3",
            cycle=("0", "1", "3")[point],
            raw_record_ref=f"obs-{i}",
            dbc10_mg_ml=str(readings[column][point]),
        )
        if point:
            r.update(
                cip_protocol="mock",
                cip_approval_ref=f"doc-{product}",
                agent="mock",
                concentration_M="1",
                contact_min="2",
                cip_pH="7",
                cip_temp_C="20",
            )
            if r["arm"] == "feed":
                r.update(
                    feed_lot="test",
                    feed_conc_mg_ml="1",
                    target_loaded_g="10",
                    target_recovered_g="8",
                    purity_pct=str(95 + product),
                )
    return rows


@pytest.fixture
def costs(observations):
    rows = []
    for i in (4, 10):
        for cycle in (1, 2, 3):
            obs = observations[i + int(cycle == 3)]
            row = {
                k: obs[k]
                for k in (
                    "family block_id material arm column_id resin_lot analyte_id "
                    "target_loaded_g target_recovered_g dbc10_mg_ml purity_pct "
                    "feed_lot cip_protocol"
                ).split()
            }
            row.update(
                raw_record_ref=f"cost-{i}-{cycle}",
                policy_id="mock",
                currency="CNY",
                min_dbc10_mg_ml="20",
                min_recovery_pct="80",
                min_purity_pct="95",
                planned_cycles="3",
                resin_cost="10" if cycle == 1 else "0",
                cycle=str(cycle),
                cleaning_cost="1",
                downtime_cost="1",
                other_qc_pass="0" if i == 4 and cycle == 2 else "1",
            )
            rows.append(row)
    return rows


def test_two_arm_contrasts(pairs, observations):
    observations[4]["leached_ligand_ppm"] = "1"
    observations[11].update(breakthrough_ml="36", void_ml="1", dbc10_mg_ml="")
    initial = deepcopy(observations)
    (block,) = pairs.evaluate(reversed(observations))
    assert observations == initial
    assert json.loads(json.dumps(block, allow_nan=False)) == block
    assert block["materials"] == list(pairs.base.PAIRS["A"])
    assert block["scope"] == "same_cip"
    assert block["cip_approval_refs"] == ["doc-0", "doc-1"]
    assert block["economics"] is None
    assert block["contrasts"]["interim"]["feed_minus_buffer_change_mg_ml"] == [-6, -2]
    end = block["contrasts"]["endpoint"]
    assert end["feed_change_mg_ml"] == [-16, -15]
    assert end["buffer_change_mg_ml"] == [-4, -6]
    assert end["feed_minus_buffer_change_mg_ml"] == [-12, -9]
    assert end["feed_minus_buffer_change_delta_mg_ml"] == 3
    assert end["feed_minus_buffer_retention_pp"] == [-20, -10]
    assert end["feed_minus_buffer_retention_delta_pp"] == 10
    middle = block["arms"]["feed"]["timepoints"]["interim"]
    assert middle["leached_ligand_ppm"] == [1, None]
    assert middle["leached_ligand_delta_ppm"] is None
    assert middle["purity_delta_pp"] == 1


def test_distinct_approved_protocols(pairs, observations, costs):
    for r in observations[6:]:
        if r["cycle"] != "0":
            r.update(cip_protocol="other", contact_min="4")
    for r in costs[3:]:
        r["cip_protocol"] = "other"
    (result,) = pairs.evaluate(observations, costs)
    assert result["scope"] == "material_plus_process"
    assert result["economics"]["columns"][0]["qualified_cycles"] == 2


def test_two_blocks_and_duplicate_source(pairs, observations):
    second = [
        dict(
            r,
            block_id="2",
            column_id="2-" + r["column_id"],
            raw_record_ref="2-" + r["raw_record_ref"],
        )
        for r in observations
    ]
    blocks = pairs.evaluate(observations + second)
    assert [b["block_id"] for b in blocks] == ["2", "test"]
    second[0]["raw_record_ref"] = observations[0]["raw_record_ref"]
    with pytest.raises(ValueError, match="raw_record_ref"):
        pairs.evaluate(observations + second)


def test_missing_arm_or_column_reuse(pairs, observations):
    feed_only = [r for r in observations if r["arm"] == "feed"]
    with pytest.raises(ValueError, match="both"):
        pairs.evaluate(feed_only)
    for r in observations[3:6]:
        r["column_id"] = observations[0]["column_id"]
    with pytest.raises(ValueError, match="Column reused"):
        pairs.evaluate(observations)


@pytest.mark.parametrize("field", ("cip_protocol", "contact_min", "cip_pH", "cip_temp_C"))
def test_cip_cannot_vary_by_arm(pairs, observations, field):
    for r in observations:
        if r["arm"] == "feed" and r["cycle"] != "0":
            r[field] = "8"
    with pytest.raises(ValueError, match=field):
        pairs.evaluate(observations)


@pytest.mark.parametrize(
    "i,key,value",
    [
        (0, "bed_height_cm", ""),
        (0, "format_subclass_light_chain", ""),
        (1, "cip_approval_ref", "unknown"),
        (1, "cip_approval_ref", "other"),
        (2, "cip_temp_C", ""),
        (2, "assay_conc_mg_ml", ""),
        (2, "assay_pH", ""),
        (3, "feed_lot", "feed"),
        (4, "feed_conc_mg_ml", ""),
        (4, "target_loaded_g", "11"),
        (4, "target_recovered_g", ""),
        (5, "purity_pct", ""),
        (6, "assay_temp_C", "21"),
        (7, "bed_ml", "4"),
        (8, "dbc10_mg_ml", "1e500"),
        (9, "pressure_drop_bar", "NaN"),
        (10, "concentration_M", ""),
        (11, "assay_protocol", "other"),
    ],
)
def test_invalid_observation(pairs, observations, i, key, value):
    observations[i][key] = value
    with pytest.raises(ValueError):
        pairs.evaluate(observations)


@pytest.mark.parametrize(
    "placeholder", ["pending", " Pending ", "NA", "None", "待核", "待定", "TBD"]
)
def test_uniform_placeholder_is_not_an_approval(pairs, observations, placeholder):
    for row in observations:
        if row["cycle"] != "0":
            row["cip_approval_ref"] = placeholder
    with pytest.raises(ValueError, match="cip_approval_ref"):
        pairs.evaluate(observations)


def test_costs_including_failed_cycle_and_zero_output(pairs, observations, costs):
    costs[0].update(raw_record_ref=observations[4]["raw_record_ref"], min_recovery_pct="80.0")
    initial = deepcopy(costs)
    result = pairs.evaluate(observations, reversed(costs))[0]["economics"]
    assert costs == initial
    assert result["total_cost_delta"] == "0"
    assert result["qualified_target_g_delta"] == "8"
    assert float(result["cost_per_qualified_g_delta"]) == pytest.approx(16 / 24 - 16 / 16)
    assert result["columns"][0]["cost_per_qualified_g"] == "1"
    for r in costs[:3]:
        r["other_qc_pass"] = "0"
    empty = pairs.evaluate(observations, costs)[0]["economics"]
    assert empty["columns"][0]["total_cost"] == "16"
    assert empty["columns"][0]["cost_per_qualified_g"] is None
    assert empty["cost_per_qualified_g_delta"] is None


@pytest.mark.parametrize(
    "key,value",
    [
        ("policy_id", "other"),
        ("currency", "USD"),
        ("min_dbc10_mg_ml", "30"),
        ("min_recovery_pct", "90"),
        ("min_purity_pct", "90"),
        ("planned_cycles", "4"),
        ("block_id", "other"),
        ("material", "MabSelect SuRe LX"),
        ("analyte_id", "other"),
        ("resin_lot", "other"),
        ("feed_lot", "other"),
        ("cip_protocol", "other"),
    ],
)
def test_mismatched_ledger_identity_or_policy(pairs, observations, costs, key, value):
    for r in costs[3:]:
        r[key] = value
    with pytest.raises(ValueError):
        pairs.evaluate(observations, costs)


@pytest.mark.parametrize(
    "i,key,value",
    [
        (0, "raw_record_ref", "obs-11"),
        (0, "raw_record_ref", "cost-4-2"),
        (0, "target_loaded_g", "11"),
        (1, "target_loaded_g", "11"),
        (1, "cycle", "3"),
        (1, "resin_cost", "2"),
        (2, "purity_pct", "94"),
        (2, "dbc10_mg_ml", "20"),
        (2, "target_recovered_g", "7"),
        (3, "raw_record_ref", " "),
        (3, "arm", "buffer"),
        (4, "column_id", "other"),
        (5, "target_recovered_g", "11"),
    ],
)
def test_mismatched_cost_rows(pairs, observations, costs, i, key, value):
    costs[i][key] = value
    with pytest.raises(ValueError):
        pairs.evaluate(observations, costs)


def test_missing_or_partial_ledger(pairs, observations, costs):
    for supplied in ([], costs[:3], costs[1:], costs[:1] + costs[2:]):
        with pytest.raises(ValueError):
            pairs.evaluate(observations, supplied)


def test_independent_family_policies_and_order(pairs, observations, costs):
    def another_family(row):
        material = pairs.base.PAIRS["L"][pairs.base.PAIRS["A"].index(row["material"])]
        return dict(
            row,
            family="L",
            material=material,
            column_id="L-" + row["column_id"],
            raw_record_ref="L-" + row["raw_record_ref"],
        )

    observations += [another_family(row) for row in observations]
    costs += [dict(another_family(row), currency="USD") for row in costs]
    result = pairs.evaluate(observations, costs)
    assert [b["family"] for b in result] == ["A", "L"]
    assert [b["economics"]["currency"] for b in result] == ["CNY", "USD"]
    assert pairs.evaluate(reversed(observations), reversed(costs)) == result
    with pytest.raises(ValueError):
        pairs.evaluate(observations, costs[:6])
