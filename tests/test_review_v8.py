"""Test that v0.8 preserves the source split, time order, units and frozen predictions."""

import csv
import importlib.util
import json
import shutil
import sys
from collections import Counter
from statistics import mean

import duckdb
import pytest

from properties import review_v8 as room


def module(name):
    spec = importlib.util.spec_from_file_location("v8_" + name, room.REPORT / f"{name}.py")
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


freeze = module("freeze")
analysis = module("validate")


def load(name):
    with room.DATA[name].open() as fp:
        return list(csv.DictReader(fp))


def test_training_only():
    fitted = freeze.freeze()
    expected = json.loads((room.REPORT / "frozen.json").read_text())
    # Linear algebra backends can differ in the last few digits.
    expected["history"] = pytest.approx(expected["history"], abs=1e-12, rel=0)
    assert fitted == expected
    assert fitted["history"]["increment"] == pytest.approx(-13.1761904)
    assert len(fitted["training_papers"]) == 10
    reserved = {
        r["pmcid"]
        for r in analysis.read("v6_literature/papers.csv")
        if r["partition"] == "reserved"
    }
    assert not (reserved | set(fitted["training_papers"])) & {r["pmcid"] for r in load("cases")}


def test_prior_followup_and_new_sources():
    review = [r for name in ("chem", "form", "enz") for r in load(name + "_review")]
    with (room.REPORT.parent / "v7/review_queue.csv").open() as fp:
        prior = {r["pmcid"] for r in csv.DictReader(fp)}
    assert len(review) == len(prior) == 67
    assert prior == {r["pmcid"] for r in review}
    assert Counter(r["decision"] for r in review) == dict(
        extracted=34, graph=13, incompatible=16, unresolved=4
    )
    docs = load("external_documents")
    assert len({r["sha256"] for r in docs}) == len(docs) == 82
    assert len({r["pmcid"] for r in docs}) == 43
    assert {r["pmcid"] for r in docs}.isdisjoint(prior)
    assert sum(r["kind"] == "supplement" for r in docs) == 39


def test_half_time_pairing():
    rows = list(analysis.heat_cases())
    primary = [r for r in rows if r["task"] == "thermal"]
    assert len(primary) == 27
    assert len({r["pmcid"] for r in primary}) == 9
    assert len({r["block"] for r in primary}) == 10
    assert sum(r["x"] < 0 for r in primary) == 2
    assert all(r["y"] > 0 for r in primary)
    assert all(r["series"] != "row5" for r in primary if r["pmcid"] == "PMC11380507")
    hours = [float(r["half_min"]) for r in load("external_thermal") if r["half_unit"] == "h"]
    assert hours == [330, 2304]
    assert sum(r["task"] == "thermal_delta_only" for r in rows) == 3


@pytest.mark.parametrize(
    "times,expected", [([0, 1, 7, 14], (7, 14)), ([0, 14, 7, 28], (7, 14)), ([0, 1, 7], None)]
)
def test_first_doubled_time(times, expected):
    assert analysis.choose(times) == expected


def test_no_future_use():
    cases = list(analysis.histories())
    (row,) = [r for r in cases if r["task"] == "competitive_elisa"]
    assert (row["early"], row["late"]) == (168, 336)
    assert row["x"] == pytest.approx(101 / 96 * 100) and row["y"] == pytest.approx(97 / 96 * 100)
    assert len([r for r in cases if r["task"] == "binding_graph"]) == 12
    assert len([r for r in cases if r["task"] == "monomer_other_time"]) == 5
    original = list(analysis.predictions(cases))
    altered = list(analysis.predictions([dict(r, y=-1000.0) for r in cases]))
    for r, s in zip(original, altered, strict=True):
        assert r["predicted"] == s["predicted"] and r["error"] != s["error"]


def test_frozen_scores_and_sensitivity(monkeypatch):
    monkeypatch.setitem(sys.modules, "validate", analysis)
    controls = module("diagnostics")
    pairs = controls.pairing()
    assert len(pairs) == 8 and len({r["pmcid"] for r in pairs}) == 7
    assert all(r["matched"] < r["shuffled_mean"] for r in pairs)
    for r in controls.binding():
        assert r["gain_low"] <= r["gain"] <= r["gain_high"]
    cases = [*analysis.heat_cases(), *analysis.histories()]
    preds = list(analysis.predictions(cases))
    scores, by = analysis.summarize(preds)
    assert len(preds) == 430 and len(scores) == 50
    for name, rows in [
        ("scores", scores),
        ("predictions", preds),
        ("cases", cases),
        ("by_paper", by),
        ("sensitivity", analysis.sensitivity(by)),
        ("pairing", pairs),
        ("graph_gain", controls.binding()),
        ("downward", controls.graph_heat()),
    ]:
        for r, s in zip(rows, load(name), strict=True):
            for col, v in r.items():
                if isinstance(v, float):
                    assert v == pytest.approx(float(s[col]), abs=1e-8)
                else:
                    assert str(v) == s[col]
    by_model = {r["model"]: r["error"] for r in scores if r["task"] == "thermal"}
    assert by_model["tm_median"] == pytest.approx(0.9055533825)
    assert mean(
        r["error"] for r in by if r["task"] == "thermal" and r["model"] == "mean"
    ) == pytest.approx(1.58390374)


@pytest.mark.skipif(not room.BASE.exists(), reason="local snapshot required")
def test_reject_modified_case(tmp_path):
    stage = tmp_path / "working.duckdb"
    shutil.copyfile(room.BASE, stage)
    with duckdb.connect(str(stage)) as db:
        room.build(db)
        assert room.verify(db)["v8_catalog"] == 214
        db.execute("update v8_predictions set observed=null where task='thermal'")
        with pytest.raises(ValueError):
            room.verify(db)
