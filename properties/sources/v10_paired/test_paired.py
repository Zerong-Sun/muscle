"""Independent checks on the static tables and prior overlap, without reopening source texts."""

import csv
import math
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    with (HERE / path).open() as fp:
        return list(csv.DictReader(fp))


def test_cells_and_quality():
    cells = read("cells.csv")
    assert len(cells) == len({(r["pmcid"], r["locator"]) for r in cells}) == 278
    assert len({r["pmcid"] for r in cells}) == 15
    for r in cells:
        if r["quality"] in ("lower_bound", "not_reported"):
            assert not r["half_min"]
    assert [
        r["half_min"] for r in cells if r["pmcid"] == "PMC11618197" and r["reference"] == "1"
    ] == ["43200.0", "21168.0", "504.0", "4.4", "2.4", "0.7"]
    assert sum(r["quality"] == "assay_context" for r in cells) == 2


def test_within_condition():
    raw = {(r["pmcid"], r["locator"]): r for r in read("cells.csv")}
    pairs = read("pairs.csv")
    lengths = Counter((r["panel"], r["material"]) for r in pairs)
    assert Counter(r["quality"] for r in pairs) == {
        "reported": 106,
        "temperature_unknown": 10,
        "one_condition": 33,
    }
    for r in pairs:
        sample, ref = [raw[r["pmcid"], k] for k in r["locator"].split(" | ")]
        for k in ["panel", "axis", "ph", "temperature_c"]:
            assert sample[k] == ref[k] == r[k]
        assert sample["quality"] == ref["quality"] == "reported"
        assert ref["reference"] == "1" and sample["reference"] == "0"
        assert ref["material"] == r["reference"] and sample["material"] == r["material"]
        assert (lengths[r["panel"], r["material"]] > 1) == (r["quality"] != "one_condition")
        assert math.isclose(
            float(r["log_ratio"]), math.log(float(sample["half_min"]) / float(ref["half_min"]))
        )
    multi = [r for r in pairs if r["quality"] == "reported"]
    assert len({(r["pmcid"], r["material"]) for r in multi}) == 34
    assert len({(r["panel"], r["material"]) for r in multi}) == 37
    assert Counter(r["legacy"] for r in multi) == dict(v7=24, v8=4, v9=17, none=61)


def test_overlap():
    for batch, path in [
        ("v7", "2026-12-18/v7/predictions.csv"),
        ("v8", "2026-12-18/v8/cases.csv"),
        ("v9", "2026-12-19/v9/cases.csv"),
    ]:
        prior = read("../../../evaluations/" + path)
        old = Counter(
            (r["pmcid"], round(float(r.get("observed", r.get("y"))), 7))
            for r in prior
            if r.get("task", "thermal") == "thermal" and r.get("model", "no_change") == "no_change"
        )
        annotated = Counter(
            (r["pmcid"], round(float(r["log_ratio"]), 7))
            for r in read("pairs.csv")
            if r["legacy"] == batch
        )
        assert not annotated - old


def test_partial_metadata():
    unknown = [r for r in read("pairs.csv") if r["quality"] == "temperature_unknown"]
    assert len(unknown) == 10
    assert {r["ph"] for r in unknown} == {"4.5", "5.0"}
    assert all(r["pmcid"] == "PMC10992289" and not r["temperature_c"] for r in unknown)
