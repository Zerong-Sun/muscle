"""Protect paper identity, study splits, reference matching and archived results."""

import csv
import importlib.util
import json
from collections import Counter
from statistics import mean

import duckdb
import numpy as np
import pytest

from properties import review_v7 as room

spec = importlib.util.spec_from_file_location("replay", room.REPORT / "replay.py")
replay = importlib.util.module_from_spec(spec)
spec.loader.exec_module(replay)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def test_review_partition():
    rows = [r for g in room.GROUPS for r in read(room.DATA[g + "_review"])]
    papers = read(room.SOURCE / "v6_literature/papers.csv")
    physical = {r["pmcid"] for r in read(room.SOURCE / "v6_literature/physics.csv")}
    expected = {
        p["pmcid"] for p in papers if p["review_status"] == "indexed" and p["partition"] == "open"
    } - physical
    assert len(expected) == len(rows) == 158
    room.check_partition(rows, expected)
    reserved = next(p["pmcid"] for p in papers if p["partition"] == "reserved")
    for change in [
        {"pmcid": rows[1]["pmcid"]},
        {"pmcid": reserved},
        {"locator": "   "},
        {"gap_zh": ""},
        {"decision": "unknown"},
    ]:
        with pytest.raises(ValueError):
            room.check_partition([dict(rows[0], **change), *rows[1:]], expected)


def test_reference_filter():
    rows = read(room.DATA["enz_thermal"]) + read(room.DATA["history_thermal"])
    assert Counter(r["status"] for r in rows) == dict(
        paired=86, temperature_conflict=18, unmeasured=17, bound=5
    )
    pairs = replay.thermal_pairs()
    assert len(pairs) == 47
    assert len({p["pmcid"] for p in pairs}) == 9
    assert len({p["panel"] for p in pairs}) == 21
    assert len({(p["pmcid"], p["material"]) for p in pairs}) == 27
    for p in pairs:
        group = [r for r in rows if r["panel"] == p["panel"] and r["status"] == "paired"]
        (ref,) = [r for r in group if r["reference"] == "1"]
        (case,) = [r for r in group if r["material"] == p["material"]]
        assert case["reference"] == "0" and case["pmcid"] == ref["pmcid"]
        assert p["locator"] == case["locator"] and p["ref_locator"] == ref["locator"]
        assert p["log_ratio"] == pytest.approx(
            np.log(float(case["half_life_min"]) / float(ref["half_life_min"]))
        )


@pytest.mark.parametrize("families", [False, True])
def test_temperature_outcome_changes_do_not_affect_held_study(families):
    pairs = replay.thermal_pairs()
    changed = "PMC3907472"
    blocked = {changed, "PMC6659274", "PMC11618197"} if families else {changed}
    altered = [dict(r, log_ratio=-999) if r["pmcid"] == changed else r for r in pairs]
    a, b = [], []
    replay.heat_eval(pairs, a, families=families)
    replay.heat_eval(altered, b, families=families)
    assert any(x["observed"] != y["observed"] for x, y in zip(a, b, strict=True))
    for x, y in zip(a, b, strict=True):
        if x["pmcid"] in blocked:
            assert x["predicted"] == y["predicted"]


def test_archived_evaluations():
    # run() also replaces all held SPR measurements with sentinel values and retests.
    out, scores, minus, overlap = replay.run()
    assert overlap == {"Fab-Fc": 3, "Fab-Fc-VHH": 0, "Fc-VHH": 3}
    assert overlap == json.loads((room.REPORT / "module_overlap.json").read_text())
    for name, result in [
        ("predictions", out),
        ("scores", scores),
        ("remove_one", minus),
        ("uncertainty", replay.uncertainty(scores)),
        ("order", replay.order_audit()),
    ]:
        saved = read(room.DATA[name])
        for r, s in zip(result, saved, strict=True):
            assert r.keys() == s.keys()
            for k, v in r.items():
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    assert v == pytest.approx(float(s[k]), abs=1e-7)
                elif k == "fold_mae":
                    assert json.loads(v) == pytest.approx(json.loads(s[k]), abs=1e-6)
                else:
                    assert str(v) == s[k]
    trials = [
        r
        for r in out
        if r["task"] == "spr" and r["model"] == "mean" and r["case"] == "pH 5.5, week 4"
    ]
    assert len(trials) == 3
    values = sorted(r["observed"] for r in trials)
    assert mean(abs(y - values[1]) for y in values) == pytest.approx(18.888889)
    (row,) = [r for r in replay.order_audit() if r["same_stage_ph"] and r["metric"] == "diameter"]
    assert row["min_endpoint_mae"] == 3.65 and row["unit"] == "nm"


@pytest.mark.skipif(not room.BASE.exists(), reason="Requires v6 archive")
def test_sql_verification_rejects_missing_predictions(tmp_path):
    target = tmp_path / "copy.duckdb"
    import shutil

    shutil.copyfile(room.BASE, target)
    with duckdb.connect(str(target)) as db:
        room.import_tables(db)
        results = room.verify(db)
        assert results["v7_predictions"] == 1456 and results["v7_scores"] == 63
        db.execute("UPDATE v7_predictions SET predicted=NULL WHERE task='ph'")
        with pytest.raises(ValueError):
            room.verify(db)


def test_history_uses_early_and_other_materials_only():
    rows, _ = replay.antibody_data()
    orig, changed = [], []
    replay.prior_eval(rows, orig)
    altered = [(*r[:-1], -9000) if r[0] == "mAb-A" and r[2] == 4 else r for r in rows]
    replay.prior_eval(altered, changed)
    test = [r for r in orig if r["task"] == "spr_late" and r["fold"] == "mAb-A"]
    assert len(test) == 14
    for a, b in zip(orig, changed, strict=True):
        if a["fold"] == "mAb-A":
            assert a["predicted"] == b["predicted"]
    late = [r for r in orig if r["task"] == "spr_late" and r["model"] == "carry_early"]
    for row in orig:
        if row["task"] == "spr_late" and row["model"] == "mean_increment":
            (prev,) = [r for r in late if (r["fold"], r["case"]) == (row["fold"], row["case"])]
            delta = mean(r["observed"] - r["predicted"] for r in late if r["fold"] != row["fold"])
            assert row["predicted"] == pytest.approx(prev["predicted"] + delta)
    no_reference = [
        r
        for r in orig
        if r["task"] == "spr_initial_matched" and r["fold"] == "mAb-D" and "7.4" in r["case"]
    ]
    assert not no_reference
