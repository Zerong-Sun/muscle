"""Reproducibility checks, including immutable release and blind partition tests."""

import csv
import importlib.util
from statistics import mean

import duckdb
import pytest

from properties import literature as room


def test_pinned_inventory():
    rows = list(room.csvrows(room.LIT / "papers.csv"))
    assert room.check_identifiers(rows) == 171
    assert sum(r["partition"] == "reserved" for r in rows) == 4
    assert all(
        r["review_status"] == "reserved" and not r["n_tables"]
        for r in rows
        if r["partition"] == "reserved"
    )
    files = list(room.csvrows(room.LIT / "documents.csv"))
    assert len({x["sha256"] for x in files}) == 415
    assert sum(x["kind"] == "supplement" for x in files) == 244


@pytest.mark.parametrize("field", ["doi", "title", "pmid", "pmcid"])
def test_incremental_dedup(field):
    a, b = list(room.csvrows(room.LIT / "papers.csv"))[:2]
    b[field] = a[field].upper()
    with pytest.raises(ValueError, match=field):
        room.check_identifiers([a, b])


def test_retracted_metadata():
    r = next(room.csvrows(room.LIT / "papers.csv"))
    r["retracted"] = "True"
    with pytest.raises(ValueError):
        room.check_identifiers([r])


def test_damaged_file(tmp_path, monkeypatch):
    monkeypatch.setattr(room, "OUT", tmp_path)
    file = tmp_path / "a.pdf"
    file.write_bytes(b"pdf")
    row = dict(size=3, local_file=str(file), sha256=room.digest(file), status="verified")
    assert room.check_assets([row]) == 1
    file.write_bytes(b"bad")
    with pytest.raises(ValueError, match="Changed"):
        room.check_assets([row])


def test_two_material_no_test_measurements():
    spec = importlib.util.spec_from_file_location("transfer", room.EVAL / "v6/transfer.py")
    transfer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(transfer)
    rows = transfer.run()
    assert len(rows) == 70
    for model, mae in [
        ("conditions", 15.468),
        ("aux_chemistry", 16.807),
        ("copy_matched_condition", 15.4),
    ]:
        assert mean(r["error_pp"] for r in rows if r["model"] == model) == pytest.approx(
            mae, abs=0.00051
        )


@pytest.mark.skipif(not (room.LOCAL / "release.json").is_file(), reason="Requires local data room")
def test_release_and_leakage():
    result = room.run(check=True)
    assert result["summary"]["distinct_supplement_files"] >= 246
    with duckdb.connect(str(room.LOCAL / "properties.duckdb"), read_only=True) as db:
        assert db.sql("select count(distinct parent_hash) from v6_development_tm").fetchone() == (
            9,
        )
        assert db.sql("select count(*) from v6_physics").fetchone() == (75,)
        assert db.sql(
            "select count(*) from v6_chem_treated where ph is not null and "
            "temperature_c is not null and duration_h is not null"
        ).fetchone() == (2,)
        assert db.sql("select count(*) from v6_md_numeric where invalid_helix").fetchone() == (5,)


@pytest.mark.skipif(not (room.LOCAL / "release.json").is_file(), reason="Requires local data room")
def test_incremental_build_and_rollback(tmp_path, monkeypatch):
    # Split the actual first intake over two staging directories. No fabricated outcomes.
    source = room.LIT
    first, second = tmp_path / "initial", tmp_path / "followup"
    first.mkdir()
    second.mkdir()
    pm = "PMC9689503"
    for name in room.CATALOG:
        records = list(room.csvrows(source / (name + ".csv")))
        for folder in [first, second]:
            with (folder / (name + ".csv")).open("w", newline="") as fp:
                writer = csv.DictWriter(fp, fieldnames=records[0])
                writer.writeheader()
                for r in records:
                    add = r.get("pmcid") == pm if name != "queries" else r["topic"] == "pressure"
                    if add == (folder == second):
                        writer.writerow(r)
    monkeypatch.setattr(room, "snapshots", lambda: [first, second])
    local = tmp_path / "local"
    first_release = room.run(local=local)
    assert room.run(local=local) == first_release
    assert first_release["summary"]["v6_papers"] == 171
    dup = second / "papers.csv"
    dup.write_text(dup.read_text() + (first / "papers.csv").read_text().splitlines(True)[1])
    with pytest.raises(ValueError, match="duplicate"):
        room.run(local=local)
    assert room.digest(local / "properties.duckdb") == first_release["database_sha256"]
