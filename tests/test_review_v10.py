"""Integrity, target leakage and common-sample tests on published summaries."""

import importlib.util
import math
import shutil
import sys
from collections import Counter
from statistics import mean

import duckdb
import pytest

from properties import review_v10 as room


def module(name):
    spec = importlib.util.spec_from_file_location("v10_" + name, room.REPORT / (name + ".py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


audit = module("benchmark")


def data(name):
    return audit.read(room.DATA[name])


def test_document_partitions():
    new = data("external_papers")
    checks = data("external_review")
    assert len(new) == len(checks) == 25
    assert {p["pmcid"] for p in new} == {p["pmcid"] for p in checks}
    assert sum(int(p["n_supplements"]) for p in new) == 33
    assert sum(int(r["hits"]) for r in data("external_queries")) == 258
    assert Counter(r["decision"] for r in checks) == dict(
        external_main10=4, external_check10=6, external_other10=15
    )
    assert len(data("external_formats")) == 33
    assert {r["filename"] for r in data("external_quarantine")}.isdisjoint(
        r["filename"] for r in data("external_documents")
    )
    assert all(r["status"] == "verified" for r in data("external_documents"))


def test_raw_and_old_targets():
    cases = audit.all_cases()
    assert Counter(r["batch"] for r in cases) == dict(v7=47, v8=27, v9=54, v10=11)
    for b, path in [("v8", audit.OLD / "v8"), ("v9", audit.HERE.parent / "v9")]:
        earlier = [
            r for r in audit.read(path / "cases.csv") if r.get("task", "thermal") == "thermal"
        ]
        assert sorted((r["pmcid"], round(r["y"], 8)) for r in cases if r["batch"] == b) == sorted(
            (r["pmcid"], round(float(r["y"]), 8)) for r in earlier
        )
    for r in cases:
        assert math.isfinite(r["x"]) and math.isfinite(r["y"])
    assert len(set(r["case_id"] for r in cases)) == len(cases)
    assert len({r["pmcid"] for r in cases if r["batch"] == "v10" and r["y"] < 0}) == 2
    assert Counter(r["status"] for r in data("external_thermal")) == {
        "primary": 15,
        "beyond_window": 13,
        "curve_conflict": 3,
    }


def published_sources(cases):
    labels = {r["pmcid"]: r["category"] for r in data("groups")}
    assert set(labels) == {r["pmcid"] for r in cases}
    assert labels == {"PMC" + i: b for b, ids in audit.BUCKETS.items() for i in ids.split()}
    edges = data("edges")
    for edge in edges:
        assert {edge["pmcid"], edge["other"]} <= labels.keys()
        for key in ("n_same_names", "parent_flag"):
            edge[key] = int(edge[key])
    return labels, edges


@pytest.mark.skipif(
    not (audit.ROOT / "outputs/properties/v6/documents").exists(),
    reason="local article archive required",
)
def test_published_sources_match_articles():
    cases = audit.all_cases()
    assert audit.sources(cases) == published_sources(cases)


def test_graph_and_component_holdout():
    cases = audit.all_cases()
    labels, edges = published_sources(cases)
    folds = data("folds")
    assert Counter(r["scheme"] for r in folds) == {
        "paper": 29,
        "source": 25,
        "category": 7,
        "replay_v8": 1,
        "replay_v9": 1,
        "new": 1,
    }
    for item in folds:
        a, b = set(item["train"].split("|")), set(item["test"].split("|"))
        assert not (a & b)
        if item["scheme"] in {"source", "category", "new"}:
            assert all(
                not ({r["pmcid"], r["other"]} & a and {r["pmcid"], r["other"]} & b) for r in edges
            )
        if item["scheme"] == "category":
            assert not {labels[k] for k in a} & {labels[k] for k in b}


def test_weighted_absolute_error_solution():
    cases = [r for r in audit.all_cases() if r["batch"] == "v7"]
    fitted = audit.fit(cases)
    for name, f in [("linear_lad", float), ("log_lad", audit.squash)]:

        def loss(beta, transform=f):
            return mean(
                audit.paper_score(
                    [dict(r, error=abs(r["y"] - beta * transform(r["x"]))) for r in study], "error"
                )
                for study in audit.group(cases, "pmcid").values()
            )

        candidates = [r["y"] / f(r["x"]) for r in cases if r["x"]]
        assert loss(fitted[name]) == pytest.approx(min(map(loss, candidates)))
    assert fitted["tm_median"] == pytest.approx(0.228352179)


def test_external_outcomes_cannot_change_predictions():
    cases = audit.all_cases()
    labels, edges = published_sources(cases)
    changed = [dict(r, y=-99) if r["batch"] == "v10" else r for r in cases]
    result, folds = audit.evaluate(changed, labels, edges)
    assert len(result) == 3332
    assert len(folds) == 64
    for actual, saved in zip(result, data("predictions"), strict=True):
        assert actual["case_id"] == saved["case_id"]
        assert actual["predicted"] == pytest.approx(float(saved["predicted"]), abs=1e-12, rel=0)
        if actual["scheme"] == "new":
            assert actual["observed"] == -99
        else:
            assert actual["observed"] == pytest.approx(float(saved["observed"]), abs=1e-12, rel=0)


def test_uncertainty_and_scores():
    scores, studies = audit.aggregate(
        [
            {**r, "error": float(r["error"]), "correct": int(r["correct"])}
            for r in data("predictions")
        ]
    )
    assert len(scores) == 42
    for actual, saved in zip(scores, data("scores"), strict=True):
        assert actual["mae"] == float(saved["mae"])
    contrasts, _ = audit.differences(studies)
    for actual, saved in zip(contrasts, data("contrasts"), strict=True):
        if actual["scheme"] == "new":
            assert actual["lo"] == actual["hi"] == ""
        else:
            assert actual["lo"] == pytest.approx(float(saved["lo"]))
        if actual["scheme"] == "source":
            assert actual["lo"] < 0 < actual["hi"]


def test_same_material_transport(monkeypatch):
    monkeypatch.setitem(sys.modules, "benchmark", audit)
    t = module("transport")
    points = t.endpoints(data("paired_pairs"))
    rows = [r for r in points if r["axis"] == "temperature"]
    assert len(rows) == 34 and len(set(r["pmcid"] for r in rows)) == 11
    assert len(points) - len(rows) == 3 and len(data("common")) == 11
    assert all(p["low"] < p["high"] for p in points)
    selected = rows[0]["pmcid"]
    original = t.predict(rows)
    alt = t.predict([dict(r, y=-99.0) if r["pmcid"] == selected else r for r in rows])
    for r, s in zip(original, alt, strict=True):
        if r["pmcid"] == selected:
            assert r["predicted"] == s["predicted"]
    assert all(r["low_origin"] == r["high_origin"] for r in data("endpoints"))


def test_negative_and_scores_are_separate():
    vals = [r for r in data("negative_comparisons") if r["status"] == "reported"]
    extra = [r for r in data("negative_extra") if r["status"] == "checked"]
    assert {r["pmcid"] for r in vals}.isdisjoint(r["pmcid"] for r in extra)
    assert Counter(r["direction"] for r in vals + extra) == dict(shorter=18, equal=1, longer=55)
    assert sum(int(r["near"]) for r in vals + extra) == 16
    assert sum(r["direction"] == "shorter" and r["tm_status"] == "matched" for r in vals) == 2
    assert all(r["n"] == "50" for r in data("fair_direct") + data("fair_ranks"))
    assert data("external_pass")[-1]["hits"] == "60"
    assert {"PMC7114132", "PMC13042536"}.isdisjoint(r["pmcid"] for r in data("cases"))


@pytest.mark.skipif(not room.BASE.is_file(), reason="requires v0.9 source snapshot")
def test_database(tmp_path):
    dest = tmp_path / "audit.duckdb"
    shutil.copyfile(room.BASE, dest)
    with duckdb.connect(str(dest)) as conn:
        room.build(conn)
        assert room.verify(conn)["v10_catalog"] == 288
        conn.execute("update v10_predictions set predicted=null where scheme='source'")
        with pytest.raises(ValueError):
            room.verify(conn)
