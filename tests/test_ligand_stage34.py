"""Public data checks and isolated, temporary round trips with fictional project fixtures."""

import json
from importlib import import_module

import duckdb
import pytest
import test_ligand_stage4 as example

pairs, observations, costs, stage, study = (
    example.pairs,
    example.observations,
    example.costs,
    example.stage,
    example.study,
)


@pytest.fixture
def snap(stage):
    return import_module("ligand_stage34")


def test_nonexchangeable_sources(snap):
    x, registry, cap, more = snap.evidence()
    assert x["source_rows"] == len(registry) + len(cap) + len(more) == 51
    assert x["A"]["cycle_51_delta_mg_ml"] == 18.9
    assert x["A"]["buffer_vs_feed_adjustment"] is None
    assert x["project_measurements"] == 0 and x["project_cost_per_qualified_g"] is None
    assert x["L"]["loaded_endpoint_delta_mg_ml"] is None
    assert x["G"]["delta_mg_ml"] is None
    assert x["L"]["capto_feed_80_retention_pct"] == {"qualifier": "greater_than", "bound": 90}
    assert sum(r["qualifier"] == "duplicate_source" for r in more) == 1
    assert (
        sum(
            r["study"] == "A_lifetime" and r["assay_rt_min"] == "" and r["load_rt_min"] == "4"
            for r in registry
        )
        == 6
    )
    assert all(r["assay_rt_min"] == "6" for r in registry if r["study"] == "A_buffer")


def test_rounded_threshold(snap):
    x = snap.evidence()[0]["A"]["rounding_sensitivity"]
    assert x["lowest_pp"] == pytest.approx(9.915259)
    assert x["highest_pp"] == pytest.approx(10.555896)
    assert not x["is_confidence_interval"]


def test_capture_tradeoffs(snap):
    data = snap.evidence()[0]["single_captures"]
    a = data["A_single_if_both_pass_equal_bed_only"]
    assert a["break_even_total_cost_ratio"] == pytest.approx(63 * 0.97 / 43)
    assert a["lifetime_cost"] is None
    for k, y, m in (("Dong_A", -19.6, 12.2), ("Dong_B", -29, 7)):
        d = data["VL_minus_LX_pp_different_processes"][k]
        assert (d["yield_pct"], d["sec_monomer_pct"], d["process_yield_pct"]) == (y, m, 0.9)


@pytest.mark.parametrize(
    "field,value",
    [
        ("load_g_l", "35"),
        ("yield_pct", "101"),
        ("material", "other"),
        ("analyte", "other"),
        ("url", ""),
        ("hcp_ppm", "NaN"),
    ],
)
def test_bad_capture(snap, field, value):
    rows = snap.s.read(snap.EXTRA["capture"])
    rows[-1][field] = value
    with pytest.raises(ValueError):
        snap.capture(rows)


def test_db_and_empty_templates(snap, tmp_path):
    pytest.importorskip("scipy")
    counts = snap.build(tmp_path)
    assert counts["specification"] == 3 and counts["decisions"] == 4
    assert not any(v for k, v in counts.items() if k.startswith("project_"))
    with pytest.raises(FileExistsError):
        snap.build(tmp_path)
    folder = tmp_path / "stage4"
    rows = snap.s.read(folder / "observations_blank.csv")
    assert len(rows) == 108 and not any(r["dbc10_mg_ml"] for r in rows)
    assert len(snap.s.read(folder / "costs_blank.csv")) == 18
    assert len(snap.s.read(folder / "registry_blank.csv")) == 9
    with pytest.raises(ValueError):
        snap.stage4.pairs.evaluate(rows)
    with duckdb.connect(str(tmp_path / "ligand_stage34.duckdb"), read_only=True) as db:
        assert db.execute("select max(recovered_g_l) from public_capture_metrics").fetchone() == (
            61.11,
        )


@pytest.mark.parametrize("failed", [True, False])
def test_archive(snap, tmp_path, study, failed):
    arc = import_module("ligand_stage4_archive")
    snap.build(tmp_path)
    if failed:
        study["registry"][-1].update(record_status="failed", failure_reason="fixture")
    paths = {}
    for k, v in study.items():
        paths[k] = tmp_path / k
        (snap.json_out if k == "spec" else snap.csv_out)(paths[k], v)
    out = tmp_path / "test.duckdb"
    opts = dict(directory=tmp_path, output=out, review_ref="fixture", **paths)
    status = arc.archive(**opts)
    assert (status == "hold_incomplete_or_failed") == failed
    with pytest.raises(FileExistsError):
        arc.archive(**opts)
    with duckdb.connect(str(out), read_only=True) as db:
        report = json.loads(db.execute("select result from project_decision").fetchone()[0])
        assert report["release_authorized"] is False
        for name, key in (
            ("registry", "registry"),
            ("observations", "observations"),
            ("ledger", "costs"),
        ):
            n = db.execute(f"select count(*) from project_{name}").fetchone()[0]
            assert n == len(study[key])
    with duckdb.connect(str(tmp_path / "ligand_stage34.duckdb"), read_only=True) as db:
        assert db.execute("select count(*) from project_decision").fetchone() == (0,)
