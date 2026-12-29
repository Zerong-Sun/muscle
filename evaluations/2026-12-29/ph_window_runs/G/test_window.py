import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import window as w

DATA = w.read(w.PANEL)
CASES = w.read(w.CASES)
SAMPLE = next(r for r in DATA if r["material"] == "PEM" and r["exposure_ph"] == "3.5")


@pytest.mark.parametrize("item", CASES, ids=[r["case_id"] for r in CASES])
def test_replay(item):
    q = {k: v for k, v in item.items() if k not in ("expected", "reason")}
    assert w.measured(DATA, q)["status"] == item["expected"]


def test_conflict():
    assert w.measured([SAMPLE, dict(SAMPLE, recovery_pct="0")], CASES[4])["status"] == "unknown"


@pytest.mark.parametrize(
    "key,value",
    [
        ("study", "Siegmund_2025"),
        ("hours", "5"),
        ("stage", "in_situ"),
        ("fraction", "filtrate"),
        ("post_delay_h", "0"),
        ("recovery_method", "A280_pre_post"),
        ("material", "unknown"),
    ],
)
def test_context(key, value):
    assert w.measured([SAMPLE], dict(CASES[4], **{key: value}))["status"] == "unknown"


def test_isolation():
    assert (
        w.measured([dict(SAMPLE, recovery_pct=""), dict(SAMPLE, study="other")], CASES[4])["status"]
        == "unknown"
    )
    r = w.measured(DATA, dict(CASES[11], material="FabL-Fc-VHHM"))
    assert r["status"] == "unknown" and r["flag"] == "above_100"
    r = w.measured(DATA, CASES[11])
    assert r["failed"] == "recovery" and r["missing"]
    assert w.measured([dict(SAMPLE, composition_usable="0")], CASES[4])["status"] == "unknown"


def test_blind():
    out = w.diagnosis(DATA)
    assert len(out) == 12
    for p in out:
        assert p["test_id"] not in p["train_ids"].split("|")
        altered = [
            dict(r, recovery_pct="1.0", post_composition_pct="99.0")
            if r["material"] == p["material"] and w.num(r["exposure_ph"]) == p["exposure_ph"]
            else r
            for r in DATA
        ]
        check = next(
            a
            for a in w.diagnosis(altered)
            if a["method"] == p["method"] and a["test_id"] == p["test_id"]
        )
        assert [check[k] for k in ("recovery_pred", "aggregate_pred")] == [
            p[k] for k in ("recovery_pred", "aggregate_pred")
        ]
    assert sum(x["true_pass"] for x in out) == 2


@pytest.mark.parametrize(
    "key", ["reference_kind", "pmcid", "formulation", "unknown_filter", "batch"]
)
def test_reject_wrong_constraints(key):
    assert w.measured(DATA, dict(CASES[8], **{key: "wrong"}))["status"] == "unknown"


def test_explicit_stage():
    r = dict(SAMPLE, stage="in_situ")
    assert w.measured([r], CASES[4])["stage"] == "in_situ"
    assert w.measured([r], dict(CASES[4], stage="post_return"))["status"] == "unknown"


@pytest.mark.parametrize(
    "invalid",
    [
        dict(flag="conflict"),
        dict(recovery_usable="0"),
        dict(composition_usable="0"),
        dict(recovery_pct=""),
    ],
)
def test_bad_value_not_used(invalid):
    data = [
        dict(r, **invalid) if r["material"] == "DENO" and r["exposure_ph"] == "3.4" else r
        for r in DATA
    ]
    preds = w.diagnosis(data)
    for p in preds:
        assert p["test_id"] != "H:DENO@3.4" and "H:DENO@3.4" not in p["train_ids"]
    assert all(
        m["unknown_truth"] == 1 and m["coverage"] == "5/6"
        for m in w.summary(preds, data)
        if m["material"] == "pooled"
    )
