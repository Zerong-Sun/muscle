"""Retrospective audit invariants and independent reproduction of the external results."""

import csv
import importlib.util
import json
import math
import shutil
from collections import Counter
from statistics import mean

import duckdb
import pytest

from properties import review_v9 as room

spec = importlib.util.spec_from_file_location("validate_v9", room.REPORT / "validate.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def load(key):
    with room.DATA[key].open() as f:
        return list(csv.DictReader(f))


def test_universe_and_search():
    papers = [
        *audit.read("v6_literature/papers.csv"),
        *audit.read("v8_external/papers.csv"),
        *load("external_papers"),
    ]
    for field in ["pmid", "doi", "pmcid", "title"]:
        assert len({p[field].casefold() for p in papers}) == len(papers) == 263
    fresh = {p["pmcid"] for p in load("external_papers")}
    assert {r["pmcid"] for r in load("external_screen") if r["status"] == "accepted"} == fresh
    assert sum(int(q["returned"]) for q in load("external_queries")) == 253
    assert sum(int(p["n_supplements"]) for p in papers) == 380
    assert {r["pmcid"] for r in load("external_review")} == fresh
    assert Counter(r["decision"] for r in load("external_review")) == {
        "external_main": 11,
        "external_check": 8,
        "external_other9": 30,
    }
    old = {r["pmcid"] for r in csv.DictReader(room.review_v8.QUEUE.open())}
    review = load("enz_review") + load("form_review")
    assert old == {r["pmcid"] for r in review}
    assert Counter(r["decision"] for r in review) == {"extracted": 13, "conflict": 4}


def test_document_audit():
    docs = load("external_documents")
    assert len({d["sha256"] for d in docs}) == len(docs) == 146
    assert all(d["status"] == "verified" for d in docs)
    assert set(d["filename"] for d in docs).isdisjoint(
        q["filename"] for q in load("external_quarantine")
    )
    (flag,) = [r for r in load("external_formats") if r["status"] == "review"]
    assert (flag["pmcid"], flag["extension"], flag["container"]) == ("PMC13729590", "csv", "xlsx")
    assert len(load("external_formats")) == 97


def test_exclusions_and_unit_conversions():
    rows = load("external_thermal")
    assert len(rows) == 111
    for r in rows:
        factor = 60 if r["half_unit"] == "h" else 1
        assert float(r["half_min"]) == pytest.approx(float(r["half_raw"].split()[0]) * factor)
    assert rows[0]["half_min"] == "324.0"
    all_pairs = audit.pairs(rows)
    assert Counter(r["status"] for r in all_pairs) == {
        "primary": 54,
        "duration_extrapolated": 6,
        "assay_context": 21,
        "method_conflict": 5,
        "text_conflict": 3,
    }
    assert {r["status"] for r in all_pairs if r["ratio"] == 1} == {"assay_context"}
    assert sum(r["status"] == "primary" and r["direction"] == "shorter" for r in all_pairs) == 8
    assert len({(r["pmcid"], r["series"]) for r in all_pairs if r["status"] == "primary"}) == 41


def test_boundary_and_independence():
    base = load("external_thermal")[0]
    records = [dict(base, half_min="100")] + [
        dict(base, material=str(v), reference="0", half_min=str(v)) for v in [89, 90, 100, 110, 111]
    ]
    assert [r["near"] for r in audit.pairs(records)] == [0, 1, 1, 1, 0]
    main = [r for r in audit.pairs(load("external_thermal")) if r["status"] == "primary"]
    assert not set(audit.PARAM["training_papers"]) & {r["pmcid"] for r in main}
    regular = audit.predictions(main)
    changed = audit.predictions([dict(r, y=-100.0, ratio=0.0, direction="shorter") for r in main])
    for r, s in zip(regular, changed, strict=True):
        assert r["predicted"] == s["predicted"] and r["error"] != s["error"]
    assert len(regular) == 270
    for actual, stored in zip(regular, load("predictions"), strict=True):
        assert {k: str(v) for k, v in actual.items()} == stored


def test_study_weights_and_signs():
    cases = load("cases")
    assert Counter(c["direction"] for c in cases) == {"shorter": 8, "longer": 46}
    assert sum(int(c["near"]) for c in cases) == 3
    assert len({c["pmcid"] for c in cases if c["direction"] == "shorter"}) == 2
    studies = {c["pmcid"] for c in cases}
    for m in audit.PARAM["thermal"]:
        errors = []
        for p in studies:
            group = [r for r in cases if r["pmcid"] == p]
            errors.append(
                mean(
                    mean(
                        abs(audit.estimate(float(r["x"]), m) - math.log(float(r["ratio"])))
                        for r in group
                        if r["block"] == b
                    )
                    for b in {r["block"] for r in group}
                )
            )
        row = next(s for s in load("scores") if s["task"] == "thermal" and s["model"] == m)
        assert mean(errors) == pytest.approx(float(row["error"]))
    assert sum(int(r["correct"]) for r in load("predictions") if r["model"] == "tm_median") == 49
    assert len(load("repeated")) == 2
    assert all(
        int(r["materials"]) > 0 and float(r["constant_mae_floor"]) > 0 for r in load("repeated")
    )
    assert sum(float(r["tm_median"]) < float(r["median"]) for r in load("by_paper")) == 4


def test_unmatched_data():
    assert sum(r["quality"] == "reported" for r in load("form_pressure")) == 296
    assert sum(r["quality"] == "digitized" for r in load("form_paired")) == 12
    assert sum(r["quality"] == "graph_estimate" for r in load("enz_graph_points")) == 40
    assert all(r["quality"] == "quarantine" for r in load("enz_conflicts"))
    cov = json.loads((room.REPORT / "ph/coverage.json").read_text())
    assert cov["n_matched_variants"] == cov["n_matched_parents"] == 0
    assert not cov["inference_performed"]


@pytest.mark.skipif(not room.BASE.exists(), reason="local v0.8 snapshot required")
def test_database_rebuild_and_drift(tmp_path):
    copy = tmp_path / "working.duckdb"
    shutil.copyfile(room.BASE, copy)
    with duckdb.connect(str(copy)) as db:
        room.build(db)
        assert room.verify(db)["v9_recalculated"] == 5
        db.execute("update v9_external_thermal set half_min='10' where pmcid='PMC3299623'")
        with pytest.raises(ValueError):
            room.verify(db)
