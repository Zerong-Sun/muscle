"""Executable checks for the second non-enzyme review snapshot."""

import shutil
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import database_followup as ds  # noqa: E402
import isolation  # noqa: E402
import merge  # noqa: E402
from linkage import HERE, read, sha  # noqa: E402
from register import manifest  # noqa: E402

FULL = (HERE / "results/membership.csv").exists()


def test_aggregate_arithmetic():
    rows = read(HERE / "results/counts.csv")
    totals = rows.pop()
    for col in totals.keys() - {"stream"}:
        assert sum(int(r[col]) for r in rows) == int(totals[col])
    assert int(totals["records"]) - int(totals["previous"]) - 3 == 113
    assert sum(int(totals[k]) for k in ["exact", "estimates", "bounds", "qualitative"]) == 113
    assert int(totals["exact"]) - int(totals["exact_baselines"]) == 52
    leads = read(HERE / "results/f_triage.csv")
    assert len({r["pmcid"] for r in leads}) == 25
    assert sum(r["readiness"].endswith("_gradient") for r in leads) == 13


def test_injected_overlap():
    assert len(isolation.safety_checks()) == 14
    cases = [
        dict(block=b, admission="strict_target", signature="same", doi="doi:shared")
        for b in ("a", "b")
    ]
    assert isolation.forbidden_overlap(cases, ["train", "test"], True)
    assert not isolation.forbidden_overlap(cases, ["train", "test"], False)
    with pytest.raises(ValueError, match="populated"):
        isolation.assess(cases)
    cases[1].update(signature="different", secondary="same")
    with pytest.raises(ValueError, match="populated"):
        isolation.assess(cases)
    cases[1]["block"] = "a"
    assert all(r["folds"] == 0 for r in isolation.assess(cases))


def measurements():
    common = dict(
        study="mock",
        material="object",
        identity="entity",
        method="device",
        arm="a",
        endpoint="signal",
        unit="unit",
        denominator="ref",
        quality="exact",
        rights="open",
        context_id="sample",
        ph="8",
        hours="1",
        temp_c="1",
        return_ph="",
        delay_h="",
        reference_id="b",
        value="2",
    )
    return [
        dict(common, record_id="b", stage="baseline"),
        dict(common, record_id="i", stage="during"),
        dict(common, record_id="r", stage="returned", delay_h="1", return_ph="7"),
    ]


def test_no_false_recovery():
    group = measurements()
    assert not merge.evaluate(group, "recovery")
    assert merge.evaluate(group, "recovery", aliquot_verified=True)
    for field in [
        "temp_c",
        "hours",
        "ph",
        "reference_id",
        "arm",
        "method",
        "denominator",
        "context_id",
        "rights",
        "quality",
        "identity",
        "material",
        "study",
        "unit",
        "return_ph",
        "delay_h",
    ]:
        changed = measurements()
        changed[-1][field] = "" if field in ("delay_h", "return_ph") else "3"
        assert not merge.evaluate(changed, "recovery", aliquot_verified=True), field


def test_matched_gradient():
    r = measurements()[1]
    other = dict(r, record_id="j", ph="9")
    assert merge.evaluate([r, other], "gradient")
    for key, val in dict(
        ph="8",
        hours="2",
        temp_c="",
        material="other",
        quality="estimate",
        identity="unknown",
        context_id="different",
        denominator="other",
        rights="restricted",
    ).items():
        assert not merge.evaluate([r, dict(other, **{key: val})], "gradient"), key


def test_verified_shared_and_rebuild(tmp_path):
    ds.run(ds.SHARED, False, True)
    ds.run(tmp_path, False)
    assert sha(tmp_path / "ph_window.sqlite") == sha(ds.SHARED / "ph_window.sqlite")
    with closing(ds.connect(tmp_path / "ph_window.sqlite")) as db:
        tables = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        hidden = {r["table_name"] for r in manifest(False) if r["scope"] == "local"}
        assert len(hidden) == 22 and not tables.intersection(hidden)
    with pytest.raises(ValueError, match="empty"):
        ds.run(tmp_path, False)


@pytest.mark.parametrize(
    "command",
    [
        "UPDATE p2_counts SET previous='0' WHERE stream='total'",
        "CREATE TABLE p2_extra(value TEXT)",
        "DELETE FROM p2_checks WHERE task='C2'",
    ],
)
def test_corruption_detected(tmp_path, command):
    path = tmp_path / "damage.sqlite"
    shutil.copyfile(ds.SHARED / "ph_window.sqlite", path)
    with closing(sqlite3.connect(path)) as db, db:
        db.execute(command)
    with pytest.raises(ValueError):
        ds.validate(path, False)


@pytest.mark.skipif(not FULL, reason="local evidence only")
def test_replay(tmp_path):
    merge.run(tmp_path)
    assert len(list(tmp_path.iterdir())) == 11
    for p in tmp_path.iterdir():
        assert sha(p) == sha(HERE / "results" / p.name)
    for r in read(HERE / "results/f_triage.csv"):
        assert sha(ds.LOCAL / "sources/f_triage" / (r["pmcid"] + ".xml")) == r["raw_sha256"]
    for r in read(HERE / "recovery/source_files.csv"):
        assert sha(ds.LOCAL / "sources/recovery" / r["file"]) == r["sha256"]
    for r in read(HERE / "gradient/xml_manifest.csv"):
        assert sha(ds.LOCAL / "sources/gradient" / r["url"].split("/")[-1]) == r["sha256"]


@pytest.mark.skipif(not FULL, reason="local evidence only")
def test_local_views():
    ds.run(ds.LOCAL, True, True)
    with closing(ds.connect(ds.LOCAL / "ph_window.sqlite")) as db:
        assert db.execute(
            "SELECT count(*) FROM v2_new_evidence WHERE linked_rows=4"
        ).fetchone() == (1,)
        q = """SELECT count(*) FROM v2_new_evidence WHERE quality='exact' AND stage<>'baseline'
          AND identity='entity' AND rights='open'"""
        assert db.execute(q).fetchone() == (25,)
        assert db.execute("""SELECT count(*) FROM v2_within_protocol WHERE
         admission='nc_fixed_process' AND endpoint='yield'""").fetchone() == (29,)
